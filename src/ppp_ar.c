/*------------------------------------------------------------------------------
* ppp_ar.c : ppp ambiguity resolution (CNES OSB + EWL/WL/NL + LOO Partial AR)
*
* references :
*    [1] D.Laurichesse et al., Integer ambiguity resolution on undifferenced
*        GPS phase measurements and its application to PPP, Navigation, 2009
*    [2] J.Geng et al., Rapid re-convergence to ambiguity-fixed solutions in
*        precise point positioning, J. Geodesy, 2010
*
*-----------------------------------------------------------------------------*/
#include "rtklib.h"

#define SQR(x)      ((x)*(x))
#define SQRT(x)     ((x)<=0.0||(x)!=(x)?0.0:sqrt(x))
#define MAX(x,y)    ((x)>(y)?(x):(y))
#define MIN(x,y)    ((x)<(y)?(x):(y))
#define ROUND(x)    ((int)floor((x)+0.5))

/* number and index of states (must match src/ppp.c) */
#define NF(opt)     ((opt)->ionoopt==IONOOPT_IFLC?1:(opt)->nf)
#define NP(opt)     ((opt)->dynamics?9:3)
#define NC(opt)     (NSYS)
#define NT(opt)     ((opt)->tropopt<TROPOPT_EST?0:((opt)->tropopt==TROPOPT_EST?1:3))
#define NI(opt)     ((opt)->ionoopt==IONOOPT_EST?MAXSAT:0)
#define ND(opt)     ((opt)->nf>=3?NSYS:0)
#define NR(opt)     (NP(opt)+NC(opt)+NT(opt)+NI(opt)+ND(opt))
#define IB(s,f,opt) (NR(opt)+MAXSAT*(f)+(s)-1)

#define MIN_FIX_SATS    4           /* default min SD ambiguities for fixing */
#define THRES_WL_FRAC   0.25        /* max WL/EWL fractional dev (cycles) */
#define THRES_WL_SINGLE 0.18        /* max WL/EWL frac dev for 1-epoch lock */
#define VAR_HOLD_AMB    SQR(0.001)  /* constraint variance for fixed amb (m^2) */
#define MAX_PAR_ITERS   16          /* max partial ambiguity rejection steps */

typedef struct {
    int sat;
    int sys;
    int obs_idx;
    int f2;
    int has_ewl,ewl_fa;
    double el;
    int lock;
    double freq1,freq2,freq3;
    double lam_nl,c_wl;
    double mw_cyc,mw_std;
    double ewl_cyc,ewl_std;
} ar_cand_t;

typedef struct {
    int sat_i,sat_r;
    int f2_i,f2_r;
    int ib_i0,ib_r0;
    int ib_i1,ib_r1;
    int ib_i2,ib_r2;
    int sys;
    int n_wl;
    int has_ewl,ewl_fa;
    int n_ewl;
    double el;
    int lock;
    double freq1,freq2,freq3;
    double lam_nl,c_wl;
    int active;
} ar_sd_t;

/* satellite nadir antenna phase center variation --------------------------*/
static void sat_antpcv(const double *rs, const double *rr, const pcv_t *pcv,
                       double *dant)
{
    double ru[3],rz[3],eu[3],ez[3],cosa,nadir;
    int i;

    for (i=0;i<3;i++) {
        ru[i]=rr[i]-rs[i];
        rz[i]=-rs[i];
    }
    if (!normv3(ru,eu)||!normv3(rz,ez)) return;
    cosa=dot(eu,ez,3);
    cosa=cosa<-1.0?-1.0:(cosa>1.0?1.0:cosa);
    nadir=acos(cosa);
    antmodel_s(pcv,nadir,dant);
}
/* check whether satellite/constellation is enabled for PPP-AR ---------------*/
static int ar_sys_enabled(int sat, const prcopt_t *opt)
{
    int prn=0,sys=satsys(sat,&prn);
    if (sys==SYS_GPS) return opt->gpsmodear!=0;
    if (sys==SYS_GAL) return 1;
    if (sys==SYS_QZS) return 1;
    if (sys==SYS_CMP) return opt->bdsmodear!=0&&prn>5&&prn<59; /* exclude BDS GEOs */
    return 0;
}
/* accumulate elevation-weighted MW mean and variance in ambc slot slot_idx -*/
static void accum_mw(ambc_t *ambc, int slot, gtime_t time, double mw_cyc,
                     double el, int reset)
{
    double w,wn,d;

    if (reset||(ambc->n[slot]>0&&
        (fabs(timediff(time,ambc->epoch[slot]))>120.0||
         fabs(mw_cyc-ambc->LC[slot])>1.5))) {
        ambc->n[slot]=0;
        ambc->LC[slot]=0.0;
        ambc->LCv[slot]=0.0;
        ambc->LCv[slot+1]=0.0;
    }
    w=MAX(SQR(sin(el)),0.01);
    if (ambc->n[slot]==0) {
        ambc->LC[slot]=mw_cyc;
        ambc->LCv[slot]=SQR(0.25);
        ambc->LCv[slot+1]=w;
        ambc->n[slot]=1;
    }
    else {
        wn=ambc->LCv[slot+1]+w;
        d=mw_cyc-ambc->LC[slot];
        ambc->LC[slot]+=(w/wn)*d;
        ambc->LCv[slot]=(ambc->LCv[slot]*ambc->LCv[slot+1]+w*d*(mw_cyc-ambc->LC[slot]))/wn;
        ambc->LCv[slot+1]=wn;
        ambc->n[slot]++;
    }
    ambc->epoch[slot]=time;
}
/* compute single MW observable in cycles between freq indices fa and fb -----*/
static double calc_mw_pair(const obsd_t *obs, int fa, int fb,
                           double fa_hz, double fb_hz,
                           const double *cb, const double *pb,
                           const double *dants, const double *dantr)
{
    double La=obs->L[fa]*(CLIGHT/fa_hz)-pb[fa]-dants[fa]-dantr[fa];
    double Lb=obs->L[fb]*(CLIGHT/fb_hz)-pb[fb]-dants[fb]-dantr[fb];
    double Pa=obs->P[fa]-cb[fa]-dants[fa]-dantr[fa];
    double Pb=obs->P[fb]-cb[fb]-dants[fb]-dantr[fb];
    double lam_w=CLIGHT/(fa_hz-fb_hz);

    return ((fa_hz*La-fb_hz*Lb)/(fa_hz-fb_hz)-(fa_hz*Pa+fb_hz*Pb)/(fa_hz+fb_hz))/lam_w;
}
/* update OSB/PCO-corrected WL (slot 0) and EWL (slot 2) MW averages --------*/
static void update_mw(rtk_t *rtk, const obsd_t *obs, int n, const int *exc,
                      const nav_t *nav, const double *azel, const double *x,
                      ar_cand_t *cand, int *ncand)
{
    const prcopt_t *opt=&rtk->opt;
    double rs[6],dts[2],var,dantr[NFREQ]={0},dants[NFREQ]={0};
    double dant_if[3]={0},dant_f[3]={0},e[3];
    double cb[NFREQ]={0},pb[NFREQ]={0},freq[NFREQ]={0};
    double el,mw_wl,mw_ewl;
    int has_pb[NFREQ]={0},valid[NFREQ]={0};
    int i,f,k,sat,sys,f2,svh,have_pos,slip_wl,slip_ewl,has_ewl,ewl_fa;
    ambc_t *ambc;

    *ncand=0;
    for (i=0;i<n&&i<MAXOBS;i++) {
        if (exc[i]) continue;
        sat=obs[i].sat;
        if (sat<=0||sat>MAXSAT) continue;
        sys=satsys(sat,NULL);
        if (!ar_sys_enabled(sat,opt)) continue;
        if (!rtk->ssat[sat-1].vs||!rtk->ssat[sat-1].vsat[0]) continue;

        el=azel[1+i*2];
        if (el<opt->elmin||el<opt->elmaskar) continue;

        /* inspect available frequencies with valid obs + code/phase OSBs */
        for (f=0;f<opt->nf&&f<NFREQ;f++) {
            valid[f]=0;
            freq[f]=sat2freq(sat,obs[i].code[f],nav);
            if (freq[f]<=0.0||obs[i].L[f]==0.0||obs[i].P[f]==0.0) continue;
            if (testsnr(0,f,el,obs[i].SNR[f],&opt->snrmask)) continue;
            if (!osbbias(nav,obs[i].time,sat,obs[i].code[f],0,&cb[f])) {
                cb[f]=code2bias(nav,sys,sat,obs[i].code[f],1);
            }
            has_pb[f]=osbbias(nav,obs[i].time,sat,obs[i].code[f],1,&pb[f]);
            if (has_pb[f]) valid[f]=1;
        }
        if (!valid[0]) continue;

        if (opt->ionoopt==IONOOPT_IFLC) {
            f2=seliflc(opt->nf,sys);
        }
        else {
            f2=valid[1]?1:(opt->nf>=3&&valid[2]?2:1);
        }
        if (f2<=0||f2>=opt->nf||f2>=NFREQ||!valid[f2]) continue;
        if (fabs(freq[0]-freq[f2])<1.0) continue;

        /* satellite and receiver antenna PCO/PCV corrections */
        memset(dants,0,sizeof(dants));
        have_pos=satpos(obs[i].time,obs[i].time,sat,opt->sateph,nav,rs,dts,&var,&svh);
        if (have_pos) {
            if (opt->posopt[0]) sat_antpcv(rs,x,nav->pcvs+sat-1,dants);
            if (opt->sateph==EPHOPT_PREC&&nav->pcvs[sat-1].sat&&geodist(rs,x,e)>0.0) {
                satantoff(obs[i].time,rs,sat,nav,dant_if);
                for (k=0;k<opt->nf&&k<NFREQ;k++) {
                    if (valid[k]&&satantpco(obs[i].time,rs,sat,k,nav,dant_f)) {
                        dants[k]+=dot(e,dant_f,3)-dot(e,dant_if,3);
                    }
                }
            }
        }
        antmodel(opt->pcvr,opt->antdel[0],azel+i*2,opt->posopt[1],dantr);
        for (k=1;k<opt->nf&&k<NFREQ;k++) {
            if (freq[k]>1.45E9) dantr[k]=dantr[0];
        }

        ambc=rtk->ambc+sat-1;

        /* primary wide-lane (0, f2) in slot 0 (variance weight in slot 1) */
        mw_wl=calc_mw_pair(obs+i,0,f2,freq[0],freq[f2],cb,pb,dants,dantr);
        slip_wl=(rtk->ssat[sat-1].slip[0]||rtk->ssat[sat-1].slip[f2]);
        accum_mw(ambc,0,obs[i].time,mw_wl,el,slip_wl);

        /* triple-frequency extra-wide-lane: pair closest freq (0 or 1) to freq 2 */
        has_ewl=0;
        ewl_fa=(valid[0]&&valid[1]&&valid[2]&&fabs(freq[0]-freq[2])<fabs(freq[1]-freq[2]))?0:1;
        if (opt->ionoopt==IONOOPT_EST&&opt->nf>=3&&valid[ewl_fa]&&valid[2]&&
            fabs(freq[ewl_fa]-freq[2])>1.0&&x[IB(sat,ewl_fa,opt)]!=0.0&&x[IB(sat,2,opt)]!=0.0) {
            mw_ewl=calc_mw_pair(obs+i,ewl_fa,2,freq[ewl_fa],freq[2],cb,pb,dants,dantr);
            slip_ewl=(rtk->ssat[sat-1].slip[ewl_fa]||rtk->ssat[sat-1].slip[2]);
            accum_mw(ambc,2,obs[i].time,mw_ewl,el,slip_ewl);
            has_ewl=1;
        }

        if (rtk->ssat[sat-1].lock[0]<opt->minlock) continue;
        if (x[IB(sat,0,opt)]==0.0) continue;
        if (opt->ionoopt==IONOOPT_EST&&x[IB(sat,f2,opt)]==0.0) continue;

        cand[*ncand].sat=sat;
        cand[*ncand].sys=sys;
        cand[*ncand].obs_idx=i;
        cand[*ncand].f2=f2;
        cand[*ncand].has_ewl=has_ewl;
        cand[*ncand].ewl_fa=ewl_fa;
        cand[*ncand].el=el;
        cand[*ncand].lock=rtk->ssat[sat-1].lock[0];
        cand[*ncand].freq1=freq[0];
        cand[*ncand].freq2=freq[f2];
        cand[*ncand].freq3=has_ewl?freq[2]:0.0;
        cand[*ncand].lam_nl=CLIGHT/(freq[0]+freq[f2]);
        cand[*ncand].c_wl=CLIGHT*freq[f2]/(freq[0]*freq[0]-freq[f2]*freq[f2]);
        cand[*ncand].mw_cyc=ambc->LC[0];
        cand[*ncand].mw_std=SQRT(MAX(ambc->LCv[0],SQR(0.05))/MAX(ambc->n[0],1));
        cand[*ncand].ewl_cyc=has_ewl?ambc->LC[2]:0.0;
        cand[*ncand].ewl_std=has_ewl?SQRT(MAX(ambc->LCv[2],SQR(0.02))/MAX(ambc->n[2],1)):0.0;
        (*ncand)++;
    }
}
/* form single-difference WL (and EWL if triple-freq) pairs ------------------*/
static int form_sd_pairs(const rtk_t *rtk, const double *x, const double *P,
                         const ar_cand_t *cand, int ncand, ar_sd_t *sd,
                         double thres_wl)
{
    static const int sys_list[]={SYS_GPS,SYS_GAL,SYS_QZS,SYS_CMP};
    const prcopt_t *opt=&rtk->opt;
    int s,f2_grp,i,j,ref,nsd=0,nx=rtk->nx,min_n,ib,has_ewl,n_ewl,min_ne;
    double best_score,score,sd_mw,frac_wl,sig_wl,std_amb,sd_ewl,frac_ewl,sig_ewl;

    for (s=0;s<4;s++) {
        int sys=sys_list[s];
        /* Group by secondary frequency index (1:L2/E5b/B3I, 2:L5/E5a/B1C) */
        for (f2_grp=1;f2_grp<=2;f2_grp++) {
            ref=-1;
            best_score=-1.0;
            for (i=0;i<ncand;i++) {
                if (cand[i].sys!=sys||cand[i].f2!=f2_grp) continue;
                ib=IB(cand[i].sat,0,opt);
                std_amb=SQRT(P[ib+ib*nx]);
                if (std_amb>5.0) continue;
                score=cand[i].el+(cand[i].lock>5?0.1:0.0)+(cand[i].has_ewl?0.05:0.0)
                     +(rtk->ambc[cand[i].sat-1].n[0]>=3?0.2:0.0)-cand[i].mw_std;
                if (score>best_score) {
                    best_score=score;
                    ref=i;
                }
            }
            if (ref<0) continue;

            for (i=0;i<ncand;i++) {
                if (i==ref||cand[i].sys!=sys||cand[i].f2!=f2_grp) continue;
                if (fabs(cand[i].freq1-cand[ref].freq1)>1.0||
                    fabs(cand[i].freq2-cand[ref].freq2)>1.0) continue;

                sd_mw=cand[i].mw_cyc-cand[ref].mw_cyc;
                j=ROUND(sd_mw);
                frac_wl=fabs(sd_mw-j);
                sig_wl=sqrt(SQR(cand[i].mw_std)+SQR(cand[ref].mw_std));
                min_n=MIN(rtk->ambc[cand[i].sat-1].n[0],rtk->ambc[cand[ref].sat-1].n[0]);

                if (frac_wl>thres_wl) continue;
                if (min_n<2&&frac_wl>THRES_WL_SINGLE) continue;
                if (sig_wl>0.40) continue;

                has_ewl=0; n_ewl=0;
                if (cand[i].has_ewl&&cand[ref].has_ewl&&
                    cand[i].ewl_fa==cand[ref].ewl_fa&&
                    fabs(cand[i].freq3-cand[ref].freq3)<1.0) {
                    sd_ewl=cand[i].ewl_cyc-cand[ref].ewl_cyc;
                    n_ewl=ROUND(sd_ewl);
                    frac_ewl=fabs(sd_ewl-n_ewl);
                    sig_ewl=sqrt(SQR(cand[i].ewl_std)+SQR(cand[ref].ewl_std));
                    min_ne=MIN(rtk->ambc[cand[i].sat-1].n[2],rtk->ambc[cand[ref].sat-1].n[2]);
                    if (frac_ewl<=thres_wl&&(min_ne>=2||frac_ewl<=THRES_WL_SINGLE)&&sig_ewl<=0.35) {
                        has_ewl=1;
                    }
                }

                sd[nsd].sat_i=cand[i].sat;
                sd[nsd].sat_r=cand[ref].sat;
                sd[nsd].f2_i=cand[i].f2;
                sd[nsd].f2_r=cand[ref].f2;
                sd[nsd].ib_i0=IB(cand[i].sat,0,opt);
                sd[nsd].ib_r0=IB(cand[ref].sat,0,opt);
                sd[nsd].ib_i1=IB(cand[i].sat,cand[i].f2,opt);
                sd[nsd].ib_r1=IB(cand[ref].sat,cand[ref].f2,opt);
                sd[nsd].ib_i2=has_ewl?IB(cand[i].sat,2,opt):0;
                sd[nsd].ib_r2=has_ewl?IB(cand[ref].sat,2,opt):0;
                sd[nsd].sys=sys;
                sd[nsd].n_wl=j;
                sd[nsd].has_ewl=has_ewl;
                sd[nsd].ewl_fa=cand[i].ewl_fa;
                sd[nsd].n_ewl=n_ewl;
                sd[nsd].el=cand[i].el;
                sd[nsd].lock=cand[i].lock;
                sd[nsd].freq1=cand[i].freq1;
                sd[nsd].freq2=cand[i].freq2;
                sd[nsd].freq3=has_ewl?cand[i].freq3:0.0;
                sd[nsd].lam_nl=cand[i].lam_nl;
                sd[nsd].c_wl=cand[i].c_wl;
                sd[nsd].active=1;
                nsd++;
            }
        }
    }
    return nsd;
}
/* build EWL+WL constrained state (xw, Pw) over currently active SD pairs ----*/
static int apply_ewl_wl(const ar_sd_t *sd, int nsd, int nx,
                        const double *x, const double *P,
                        double *xw, double *Pw,
                        double *Hw, double *vw, double *Rw)
{
    int j,nw=0,nv=0;
    double lam1,lam2,lam3;

    matcpy(xw,x,nx,1);
    matcpy(Pw,P,nx,nx);
    for (j=0;j<nsd;j++) {
        if (!sd[j].active) continue;
        nw+=sd[j].has_ewl?2:1;
    }
    if (nw<=0) return 0;

    memset(Hw,0,sizeof(double)*nx*nw);
    memset(Rw,0,sizeof(double)*nw*nw);

    for (j=0;j<nsd;j++) {
        if (!sd[j].active) continue;
        lam1=CLIGHT/sd[j].freq1;
        lam2=CLIGHT/sd[j].freq2;
        vw[nv]=(double)sd[j].n_wl-((xw[sd[j].ib_i0]-xw[sd[j].ib_r0])/lam1
                                  -(xw[sd[j].ib_i1]-xw[sd[j].ib_r1])/lam2);
        Hw[sd[j].ib_i0+nv*nx]= 1.0/lam1;
        Hw[sd[j].ib_r0+nv*nx]=-1.0/lam1;
        Hw[sd[j].ib_i1+nv*nx]=-1.0/lam2;
        Hw[sd[j].ib_r1+nv*nx]= 1.0/lam2;
        Rw[nv+nv*nw]=SQR(0.003);
        nv++;

        if (sd[j].has_ewl) {
            int ib_ia=sd[j].ewl_fa?sd[j].ib_i1:sd[j].ib_i0;
            int ib_ra=sd[j].ewl_fa?sd[j].ib_r1:sd[j].ib_r0;
            double lame_a=sd[j].ewl_fa?lam2:lam1;
            lam3=CLIGHT/sd[j].freq3;
            vw[nv]=(double)sd[j].n_ewl-((xw[ib_ia]-xw[ib_ra])/lame_a
                                       -(xw[sd[j].ib_i2]-xw[sd[j].ib_r2])/lam3);
            Hw[ib_ia+nv*nx]= 1.0/lame_a;
            Hw[ib_ra+nv*nx]=-1.0/lame_a;
            Hw[sd[j].ib_i2+nv*nx]=-1.0/lam3;
            Hw[sd[j].ib_r2+nv*nx]= 1.0/lam3;
            Rw[nv+nv*nw]=SQR(0.003);
            nv++;
        }
    }
    return filter(xw,Pw,Hw,vw,Rw,nx,nw)==0;
}
/* shared LAMBDA + Leave-One-Out Partial Ambiguity Resolution engine ----------*/
static int par_lambda_resolve(ar_sd_t *sd, int nsd, int min_par,
                              double thres_ratio, int nx,
                              const double *x_orig, const double *P_orig,
                              double *xw, double *Pw,
                              double *Hw, double *vw, double *Rw,
                              int is_iflc, int *act_idx, double *F_out,
                              double *ratio_out, double *s0_out)
{
    int i,j,k,p,q,nb=0,info=0,iter,drop_idx,fixed=0;
    double *a=mat(nsd,1),*Q=mat(nsd,nsd),*F=mat(nsd,2),s[2]={0};
    double lam_j,lam_k,cov,worst_score,sc,sinel;
    const double *x_src,*P_src;

    if (ratio_out) *ratio_out=0.0;
    if (s0_out) *s0_out=0.0;
    if (!a||!Q||!F) {
        free(a); free(Q); free(F);
        return 0;
    }

    for (iter=0;iter<=MAX_PAR_ITERS;iter++) {
        nb=0;
        for (i=0;i<nsd;i++) {
            if (sd[i].active) act_idx[nb++]=i;
        }
        if (nb<min_par) break;

        if (is_iflc) {
            x_src=x_orig;
            P_src=P_orig;
        }
        else {
            if (!apply_ewl_wl(sd,nsd,nx,x_orig,P_orig,xw,Pw,Hw,vw,Rw)) break;
            x_src=xw;
            P_src=Pw;
        }

        for (j=0;j<nb;j++) {
            p=act_idx[j];
            if (is_iflc) {
                lam_j=sd[p].lam_nl;
                a[j]=((x_src[sd[p].ib_i0]-x_src[sd[p].ib_r0])-sd[p].c_wl*sd[p].n_wl)/lam_j;
            }
            else {
                lam_j=CLIGHT/sd[p].freq1;
                a[j]=(x_src[sd[p].ib_i0]-x_src[sd[p].ib_r0])/lam_j;
            }
            for (k=j;k<nb;k++) {
                q=act_idx[k];
                lam_k=is_iflc?sd[q].lam_nl:(CLIGHT/sd[q].freq1);
                cov=P_src[sd[p].ib_i0+sd[q].ib_i0*nx]
                   -P_src[sd[p].ib_i0+sd[q].ib_r0*nx]
                   -P_src[sd[p].ib_r0+sd[q].ib_i0*nx]
                   +P_src[sd[p].ib_r0+sd[q].ib_r0*nx];
                Q[j+k*nb]=Q[k+j*nb]=cov/(lam_j*lam_k);
            }
        }
        if (!(info=lambda(nb,2,a,Q,F,s))) {
            double rat=s[0]>0.0?s[1]/s[0]:0.0;
            trace(3,"ppp_ar par iter=%d nb=%d ratio=%.2f s0=%.4f s1=%.4f\n",
                  iter,nb,rat,s[0],s[1]);
            if (s[0]>0.0&&rat>=thres_ratio&&s[0]<=MAX(12.0,2.5*nb)) {
                for (j=0;j<nb;j++) F_out[j]=F[j];
                if (ratio_out) *ratio_out=rat;
                if (s0_out) *s0_out=s[0];
                fixed=1;
                break;
            }
        }
        if (nb-1<min_par) break;
        drop_idx=-1;
        /* Leave-one-out check when quadratic misfit is inflated */
        if (info==0&&s[0]>MAX(6.0,1.2*nb)&&iter<4) {
            int sub=nb-1,skip,jj,kk,ii,oo;
            double *as=mat(sub,1),*Qs=mat(sub,sub),*Fs=mat(sub,2),ss[2];
            double best_rat=(s[0]>0.0?s[1]/s[0]:0.0),best_s0=s[0];
            if (as&&Qs&&Fs) {
                for (skip=0;skip<nb;skip++) {
                    for (jj=0,ii=0;jj<nb;jj++) {
                        if (jj==skip) continue;
                        as[ii]=a[jj];
                        for (kk=0,oo=0;kk<nb;kk++) {
                            if (kk==skip) continue;
                            Qs[ii+oo*sub]=Q[jj+kk*nb];
                            oo++;
                        }
                        ii++;
                    }
                    if (!lambda(sub,2,as,Qs,Fs,ss)&&ss[0]>0.0) {
                        double rat=ss[1]/ss[0];
                        if ((rat>best_rat*1.15&&ss[0]<s[0]*0.95)||
                            (rat>=thres_ratio&&rat>best_rat)||
                            (ss[0]<best_s0*0.65&&rat>=best_rat*0.95)) {
                            best_rat=rat;
                            best_s0=ss[0];
                            drop_idx=act_idx[skip];
                        }
                    }
                }
            }
            free(as); free(Qs); free(Fs);
        }
        if (drop_idx<0) {
            worst_score=-1.0;
            for (j=0;j<nb;j++) {
                p=act_idx[j];
                sinel=MAX(sin(sd[p].el),0.15);
                sc=SQRT(MAX(Q[j+j*nb],0.0))/sinel;
                if (sc>worst_score) {
                    worst_score=sc;
                    drop_idx=p;
                }
            }
        }
        if (drop_idx<0) break;
        sd[drop_idx].active=0;
    }

    free(a); free(Q); free(F);
    return fixed?nb:0;
}
/* compute minimum SD ambiguity subset size for PAR ------------------------*/
static int calc_min_par(int nsd, int minfixsats)
{
    int floor_sats=MAX(minfixsats,MIN_FIX_SATS);
    return (nsd>=10)?MAX(floor_sats,5):floor_sats;
}
/* resolve NL ambiguities for IONOOPT_IFLC using LAMBDA + LOO PAR -----------*/
static int resolve_iflc(rtk_t *rtk, ar_sd_t *sd, int nsd, int minfixsats,
                        double thres_ratio, double *x, double *P)
{
    int j,p,nb,nx=rtk->nx,min_par;
    int *act_idx=(int *)malloc(sizeof(int)*nsd);
    double *F=mat(nsd,1),*H=zeros(nx,nsd),*v=mat(nsd,1),*R=zeros(nsd,nsd),dB_fix;

    min_par=calc_min_par(nsd,minfixsats);
    if (nsd<min_par||!act_idx||!F||!H||!v||!R) {
        free(act_idx); free(F); free(H); free(v); free(R);
        return 0;
    }

    double ratio=0.0,s0=0.0;
    nb=par_lambda_resolve(sd,nsd,min_par,thres_ratio,nx,x,P,NULL,NULL,NULL,NULL,NULL,
                          1,act_idx,F,&ratio,&s0);
    if (nb>=min_par) {
        rtk->sol.ratio=(float)MIN(ratio,999.9);
        for (j=0;j<nb;j++) {
            p=act_idx[j];
            dB_fix=sd[p].lam_nl*ROUND(F[j])+sd[p].c_wl*sd[p].n_wl;
            v[j]=dB_fix-(x[sd[p].ib_i0]-x[sd[p].ib_r0]);
            H[sd[p].ib_i0+j*nx]= 1.0;
            H[sd[p].ib_r0+j*nx]=-1.0;
            R[j+j*nb]=VAR_HOLD_AMB;
        }
        if (!filter(x,P,H,v,R,nx,nb)) {
            for (j=0;j<nb;j++) {
                p=act_idx[j];
                rtk->ssat[sd[p].sat_i-1].fix[0]=2;
                rtk->ssat[sd[p].sat_r-1].fix[0]=2;
            }
        }
        else {
            nb=0;
        }
    }

    free(act_idx); free(F); free(H); free(v); free(R);
    return nb;
}
/* resolve multi-freq uncombined ambiguities (EWL -> WL -> NL cascade) ------*/
static int resolve_est(rtk_t *rtk, ar_sd_t *sd, int nsd, int minfixsats,
                       double thres_ratio, double *x, double *P)
{
    int j,p,nb,nx=rtk->nx,nv,max_nv,min_par;
    int *act_idx;
    double *xw,*Pw,*Hw,*vw,*Rw,*F;
    double lam1,lam2,lam3,n1_fix,n2_fix,n3_fix,ratio=0.0,s0=0.0;

    min_par=calc_min_par(nsd,minfixsats);
    if (nsd<min_par) return 0;

    max_nv=3*nsd;
    act_idx=(int *)malloc(sizeof(int)*nsd);
    xw=mat(nx,1); Pw=mat(nx,nx);
    Hw=zeros(nx,max_nv); vw=mat(max_nv,1); Rw=zeros(max_nv,max_nv);
    F=mat(nsd,1);
    if (!act_idx||!xw||!Pw||!Hw||!vw||!Rw||!F) {
        free(act_idx); free(xw); free(Pw); free(Hw); free(vw); free(Rw); free(F);
        return 0;
    }

    /* Stage 1 + Stage 2: build EWL+WL on active subset and solve SD N1 via LAMBDA + LOO PAR */
    nb=par_lambda_resolve(sd,nsd,min_par,thres_ratio,nx,x,P,xw,Pw,Hw,vw,Rw,
                          0,act_idx,F,&ratio,&s0);

    /* Stage 3: constrain N1, N_f2 = N1-N_wl, and N3 = N1-N_wl-N_ewl on x, P */
    if (nb>=min_par) {
        rtk->sol.ratio=(float)MIN(ratio,999.9);
        int n_ewl_act=0;
        for (j=0;j<nb;j++) if (sd[act_idx[j]].has_ewl) n_ewl_act++;
        nv=2*nb+n_ewl_act;
        memset(Hw,0,sizeof(double)*nx*nv);
        memset(Rw,0,sizeof(double)*nv*nv);

        int row=0;
        for (j=0;j<nb;j++) {
            p=act_idx[j];
            lam1=CLIGHT/sd[p].freq1;
            lam2=CLIGHT/sd[p].freq2;
            n1_fix=(double)ROUND(F[j]);
            n2_fix=n1_fix-(double)sd[p].n_wl;

            vw[row]=lam1*n1_fix-(x[sd[p].ib_i0]-x[sd[p].ib_r0]);
            Hw[sd[p].ib_i0+row*nx]= 1.0;
            Hw[sd[p].ib_r0+row*nx]=-1.0;
            Rw[row+row*nv]=VAR_HOLD_AMB;
            row++;

            vw[row]=lam2*n2_fix-(x[sd[p].ib_i1]-x[sd[p].ib_r1]);
            Hw[sd[p].ib_i1+row*nx]= 1.0;
            Hw[sd[p].ib_r1+row*nx]=-1.0;
            Rw[row+row*nv]=VAR_HOLD_AMB;
            row++;

            if (sd[p].has_ewl) {
                lam3=CLIGHT/sd[p].freq3;
                n3_fix=(sd[p].ewl_fa?n2_fix:n1_fix)-(double)sd[p].n_ewl;
                vw[row]=lam3*n3_fix-(x[sd[p].ib_i2]-x[sd[p].ib_r2]);
                Hw[sd[p].ib_i2+row*nx]= 1.0;
                Hw[sd[p].ib_r2+row*nx]=-1.0;
                Rw[row+row*nv]=VAR_HOLD_AMB;
                row++;
            }
        }
        if (!filter(x,P,Hw,vw,Rw,nx,nv)) {
            for (j=0;j<nb;j++) {
                p=act_idx[j];
                rtk->ssat[sd[p].sat_i-1].fix[0]=2;
                rtk->ssat[sd[p].sat_r-1].fix[0]=2;
                rtk->ssat[sd[p].sat_i-1].fix[sd[p].f2_i]=2;
                rtk->ssat[sd[p].sat_r-1].fix[sd[p].f2_r]=2;
                if (sd[p].has_ewl) {
                    rtk->ssat[sd[p].sat_i-1].fix[2]=2;
                    rtk->ssat[sd[p].sat_r-1].fix[2]=2;
                }
            }
            trace(3,"ppp_ar est fixed: nsd=%d nb=%d n_ewl=%d ratio=%.2f s0=%.3f\n",
                  nsd,nb,n_ewl_act,ratio,s0);
        }
        else {
            nb=0;
        }
    }

    free(act_idx); free(xw); free(Pw); free(Hw); free(vw); free(Rw); free(F);
    return nb;
}
/* ambiguity resolution in ppp -----------------------------------------------
* args   : rtk_t  *rtk        IO  rtk control/result struct
*          obsd_t *obs        I   observation data
*          int    n           I   number of observation data
*          int    *exc        I   exclude flags (1:excluded)
*          nav_t  *nav        I   navigation data
*          double *azel       I   azimuth/elevation (rad)
*          double *x          IO  float -> fixed states
*          double *P          IO  float -> fixed covariance
* return : number of fixed SD ambiguities (0:float/unfixed)
*-----------------------------------------------------------------------------*/
extern int ppp_ar(rtk_t *rtk, const obsd_t *obs, int n, int *exc,
                  const nav_t *nav, const double *azel, double *x, double *P)
{
    const prcopt_t *opt=&rtk->opt;
    ar_cand_t cand[MAXOBS];
    ar_sd_t sd[MAXOBS];
    int ncand=0,nsd,minfixsats,nfix=0;
    double thres_wl,thres_ratio;

    if (!rtk||!obs||n<=0||!exc||!nav||!azel||!x||!P) return 0;
    if (opt->modear==ARMODE_OFF) return 0;
    if (opt->ionoopt!=IONOOPT_IFLC&&opt->ionoopt!=IONOOPT_EST) return 0;

    minfixsats=opt->minfixsats>0?opt->minfixsats:MIN_FIX_SATS;
    thres_wl  =opt->thresar[1]>0.0?opt->thresar[1]:THRES_WL_FRAC;
    thres_ratio=opt->thresar[0]>0.0?opt->thresar[0]:2.5;

    /* 1. update OSB/PCO-corrected WL & EWL MW averages */
    update_mw(rtk,obs,n,exc,nav,azel,x,cand,&ncand);
    if (ncand<minfixsats+1) return 0;

    /* 2. form WL/EWL-fixed single-difference ambiguity pairs */
    nsd=form_sd_pairs(rtk,x,P,cand,ncand,sd,thres_wl);
    rtk->nb_ar=nsd;
    if (nsd<minfixsats) return 0;

    /* 3. resolve NL ambiguities via EWL/WL/NL + LAMBDA + LOO PAR */
    if (opt->ionoopt==IONOOPT_IFLC) {
        nfix=resolve_iflc(rtk,sd,nsd,minfixsats,thres_ratio,x,P);
    }
    else {
        nfix=resolve_est(rtk,sd,nsd,minfixsats,thres_ratio,x,P);
    }
    trace(3,"ppp_ar: ncand=%d nsd=%d nfix=%d\n",ncand,nsd,nfix);
    return nfix;
}
