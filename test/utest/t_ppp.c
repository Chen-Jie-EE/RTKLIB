/*------------------------------------------------------------------------------
* rtklib unit test driver : ppp functions
*-----------------------------------------------------------------------------*/
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "../../src/rtklib.h"

/* eci2ecef() */
void utest1(void)
{
    double ep1[]={1999,3,4,0,0,0};
    double gmst,U[9];
    double U1[]={
        -0.947378027425279,        0.320116956820115,   -8.43090456427539e-005,
         -0.32011695222455,       -0.947378030590727,   -6.36592598714651e-005,
      -0.00010025094616549,   -3.33206293083182e-005,        0.999999994419742
    };
    double erpv[5]={0.06740*D2R/3600,0.24713*D2R/3600,0.649232};
    int i,j;
    
    eci2ecef(epoch2time(ep1),erpv,U,&gmst);
    
    for (i=0;i<3;i++) for (j=0;j<3;j++) {
        printf("U(%d,%d)=%15.12f %15.12f %15.12f\n",i,j,
               U[i+j*3],U1[j+i*3],U[i+j*3]-U1[j+i*3]);
        assert(fabs(U[i+j*3]-U1[j+i*3])<1E-11);
    }
    printf("%s utset1 : OK\n",__FILE__);
}
/* sunmoonpos() */
void utest2(void)
{
    double ep1[]={2010,12,31,8,9,10}; /* utc */
    double rs[]={70842740307.0837,115293403265.153,-57704700666.9715}; /* de405 */
    double rm[]={350588081.147922,29854134.6432052,-136870369.169738};
    double rsun[3],rmoon[3],erpv[5]={0};
    int i;
    
    sunmoonpos(epoch2time(ep1),erpv,rsun,rmoon,NULL);
    printf("X_sun =%15.0f %15.0f %7.4f\n",rsun [0],rs[0],(rsun [0]-rs[0])/rsun [0]);
    printf("Y_sun =%15.0f %15.0f %7.4f\n",rsun [1],rs[1],(rsun [1]-rs[1])/rsun [1]);
    printf("Z_sun =%15.0f %15.0f %7.4f\n",rsun [2],rs[2],(rsun [2]-rs[2])/rsun [2]);
    printf("X_moon=%15.0f %15.0f %7.4f\n",rmoon[0],rm[0],(rmoon[0]-rm[0])/rmoon[0]);
    printf("Y_moon=%15.0f %15.0f %7.4f\n",rmoon[1],rm[1],(rmoon[1]-rm[1])/rmoon[1]);
    printf("Z_moon=%15.0f %15.0f %7.4f\n",rmoon[2],rm[2],(rmoon[2]-rm[2])/rmoon[2]);
    
    for (i=0;i<3;i++) {
        assert(fabs((rsun [i]-rs[i])/rsun [i])<0.03);
        assert(fabs((rmoon[i]-rm[i])/rmoon[i])<0.03);
    }
    printf("%s utset2 : OK\n",__FILE__);
}
/* tidedisp() */
void utest3(void)
{
    double ep1[]={2010,6,7,1,2,3};
    double rr[]={-3957198.431,3310198.621,3737713.474}; /* TSKB */
    double dp[]={-0.05294,0.075607,0.03644};
    double dr[3]={0};
    int i;
    
    tidedisp(epoch2time(ep1),rr,1,NULL,NULL,dr);
    
    printf("X_disp=%8.5f %8.5f %8.5f\n",dr[0],dp[0],dr[0]-dp[0]);
    printf("Y_disp=%8.5f %8.5f %8.5f\n",dr[1],dp[1],dr[1]-dp[1]);
    printf("Z_disp=%8.5f %8.5f %8.5f\n",dr[2],dp[2],dr[2]-dp[2]);
    
    for (i=0;i<3;i++) {
        assert(fabs(dr[i]-dp[i])<0.0015);
    }
    printf("%s utset3 : OK\n",__FILE__);
}
/* OSB and OBX readers + lookup */
void utest4(void)
{
    const char *bia_path="/tmp/rtklib_utest_osb.bia";
    const char *obx_path="/tmp/rtklib_utest_att.obx";
    FILE *fp;
    nav_t nav={0};
    double ep0[]={2026,11,29,0,0,0},ep1[]={2026,11,29,0,0,15};
    double b0=0.0,b1=0.0,ex[3],ey[3],ez[3],cr[3];
    gtime_t t0=epoch2time(ep0),t1=epoch2time(ep1);

    fp=fopen(bia_path,"w");
    assert(fp!=NULL);
    fprintf(fp,"%%=BIA 1.00 CNT 2026:333:00000\n+BIAS/SOLUTION\n");
    fprintf(fp," OSB       G01           C1C       2026:333:00000 2026:333:00030 ns                 10.0000\n");
    fprintf(fp," OSB       G01           L1C       2026:333:00000 2026:333:00030 ns                  1.0000\n");
    fprintf(fp," OSB       G01           L1C       2026:333:00030 2026:333:00060 ns                  2.0000\n");
    fprintf(fp," OSB       E02           L7X       2026:333:00000 2026:333:00030 ns                 -0.5000\n");
    fprintf(fp,"-BIAS/SOLUTION\n");
    fclose(fp);

    fp=fopen(obx_path,"w");
    assert(fp!=NULL);
    fprintf(fp,"%%=ORBEX 0.09\n+EPHEMERIS/DATA\n");
    fprintf(fp,"## 2026 11 29  0  0  0.000000000000 1\n");
    fprintf(fp," ATT G01              4  1.0000000000000000  0.0000000000000000  0.0000000000000000  0.0000000000000000\n");
    fprintf(fp,"## 2026 11 29  0  0 30.000000000000 1\n");
    fprintf(fp," ATT G01              4  0.7071067811865476  0.0000000000000000  0.0000000000000000  0.7071067811865476\n");
    fprintf(fp,"-EPHEMERIS/DATA\n");
    fclose(fp);

    assert(readdcb(bia_path,&nav,NULL)==1);
    assert(osbbias(&nav,t0,satid2no("G01"),CODE_L1C,0,&b0)==1);
    assert(fabs(b0-10.0*1E-9*CLIGHT)<1E-4);
    assert(osbbias(&nav,t1,satid2no("G01"),CODE_L1C,1,&b1)==1);
    assert(fabs(b1-1.5*1E-9*CLIGHT)<1E-4);
    assert(osbbias(&nav,t0,satid2no("E02"),CODE_L7Q,1,&b0)==1);
    assert(fabs(b0+0.5*1E-9*CLIGHT)<1E-4);

    assert(readobx(obx_path,&nav)==1);
    assert(satquat(t1,satid2no("G01"),&nav,ex,ey,ez)==1);
    assert(fabs(ex[0]-sqrt(0.5))<1E-4);
    cross3(ex,ey,cr);
    assert(fabs(dot(cr,ez,3)-1.0)<1E-5);

    freenav(&nav,0xFF);
    remove(bia_path);
    remove(obx_path);
    printf("%s utest4 : OK\n",__FILE__);
}
/* ppp_ar() unit verification (WL+NL integer resolution) */
void utest5(void)
{
    const char *bia_path="/tmp/rtklib_utest_ar.bia";
    FILE *fp;
    nav_t nav={0};
    rtk_t rtk={0};
    obsd_t obs[6]={{0}};
    double ep0[]={2026,11,29,0,0,0};
    gtime_t t0=epoch2time(ep0);
    int exc[6]={0},i,k,n=6;
    int sats[6]={1,2,3,4,5,6};
    int n1_true[6]={1000,1005,998,1012,1003,995};
    int nwl_true[6]={5,3,-2,7,1,-4};
    double azel[12];
    double *xp,*Pp,lam1=CLIGHT/FREQL1,lam2=CLIGHT/FREQL2;
    double f1=FREQL1,f2=FREQL2,lam_nl=CLIGHT/(f1+f2),c_wl=CLIGHT*f2/(f1*f1-f2*f2);
    double r=2.0E7;

    fp=fopen(bia_path,"w");
    assert(fp!=NULL);
    fprintf(fp,"%%=BIA 1.00 CNT 2026:333:00000\n+BIAS/SOLUTION\n");
    for (i=0;i<n;i++) {
        fprintf(fp," OSB       G%02d           C1C       2026:333:00000 2026:333:01000 ns                  0.0000\n",sats[i]);
        fprintf(fp," OSB       G%02d           C2W       2026:333:00000 2026:333:01000 ns                  0.0000\n",sats[i]);
        fprintf(fp," OSB       G%02d           L1C       2026:333:00000 2026:333:01000 ns                  0.0000\n",sats[i]);
        fprintf(fp," OSB       G%02d           L2W       2026:333:00000 2026:333:01000 ns                  0.0000\n",sats[i]);
    }
    fprintf(fp,"-BIAS/SOLUTION\n");
    fclose(fp);
    assert(readdcb(bia_path,&nav,NULL)==1);

    prcopt_t opt=prcopt_default;
    opt.mode=PMODE_PPP_KINEMA;
    opt.dynamics=0;
    opt.sateph=EPHOPT_BRDC;
    opt.ionoopt=IONOOPT_IFLC;
    opt.tropopt=TROPOPT_EST;
    opt.navsys=SYS_GPS;
    opt.modear=ARMODE_CONT;
    opt.posopt[0]=opt.posopt[1]=0;
    opt.minfixsats=4;
    opt.thresar[0]=2.5;
    rtk.opt=opt;
    rtk.nx=rtk.na=pppnx(&opt);
    xp=zeros(rtk.nx,1);
    Pp=zeros(rtk.nx,rtk.nx);
    for (i=0;i<rtk.nx;i++) Pp[i+i*rtk.nx]=0.01;

    int nr=3+NSYS+1; /* NP=3, NC=NSYS, NT=1 */
    for (i=0;i<n;i++) {
        int s=sats[i];
        int n2=n1_true[i]-nwl_true[i];
        obs[i].time=t0; obs[i].sat=s; obs[i].rcv=1;
        obs[i].code[0]=CODE_L1C; obs[i].code[1]=CODE_L2W;
        obs[i].SNR[0]=obs[i].SNR[1]=(uint16_t)(45.0/0.001);
        obs[i].P[0]=r; obs[i].P[1]=r;
        obs[i].L[0]=r/lam1+(double)n1_true[i]+0.01;
        obs[i].L[1]=r/lam2+(double)n2+0.01;
        azel[2*i]=0.5*i;
        azel[2*i+1]=(25.0+10.0*i)*D2R;
        rtk.ssat[s-1].vs=1;
        rtk.ssat[s-1].vsat[0]=1;
        rtk.ssat[s-1].lock[0]=5;
        k=nr+(s-1);
        xp[k]=lam_nl*(n1_true[i]+0.05*(i%2?1:-1))+c_wl*nwl_true[i];
        Pp[k+k*rtk.nx]=0.0004; /* std = 2cm */
    }
    int nfix=ppp_ar(&rtk,obs,n,exc,&nav,azel,xp,Pp);
    assert(nfix==5);
    /* Verify fixed SD B_IF matches exact integer target */
    int ref=sats[n-1]; /* highest el = 75 deg */
    int kr=nr+(ref-1);
    for (i=0;i<n-1;i++) {
        int s=sats[i];
        int ks=nr+(s-1);
        double dB_fix=xp[ks]-xp[kr];
        double dB_exp=lam_nl*(n1_true[i]-n1_true[n-1])+c_wl*(nwl_true[i]-nwl_true[n-1]);
        assert(fabs(dB_fix-dB_exp)<0.005);
        assert(rtk.ssat[s-1].fix[0]==2);
    }

    free(xp); free(Pp);
    freenav(&nav,0xFF);
    remove(bia_path);
    printf("%s utest5 : OK\n",__FILE__);
}
/* triple-frequency uncombined EWL + WL + NL PPP-AR unit test */
void utest6(void)
{
    const char *bia_path="/tmp/rtklib_utest_3f.bia";
    FILE *fp;
    nav_t nav={0};
    rtk_t rtk={0};
    obsd_t obs[6]={{0}};
    double ep0[]={2026,11,29,0,0,0};
    gtime_t t0=epoch2time(ep0);
    int exc[6]={0},i,n=6;
    int sats[6]={1,2,3,4,5,6};
    int n1_true[6]={1000,1005,998,1012,1003,995};
    int nwl_true[6]={4,-2,7,1,-3,5};
    int newl_true[6]={2,-1,0,3,-2,1};
    double azel[12];
    double *xp,*Pp,lam1=CLIGHT/FREQL1,lam2=CLIGHT/FREQL2,lam3=CLIGHT/FREQL5;
    double r=2.0E7,stec=2.5;

    fp=fopen(bia_path,"w");
    assert(fp!=NULL);
    fprintf(fp,"%%=BIA 1.00 CNT 2026:333:00000\n+BIAS/SOLUTION\n");
    for (i=0;i<n;i++) {
        fprintf(fp," OSB       G%02d           C1C       2026:333:00000 2026:333:01000 ns                  0.0000\n",sats[i]);
        fprintf(fp," OSB       G%02d           C2W       2026:333:00000 2026:333:01000 ns                  0.0000\n",sats[i]);
        fprintf(fp," OSB       G%02d           C5Q       2026:333:00000 2026:333:01000 ns                  0.0000\n",sats[i]);
        fprintf(fp," OSB       G%02d           L1C       2026:333:00000 2026:333:01000 ns                  0.0000\n",sats[i]);
        fprintf(fp," OSB       G%02d           L2W       2026:333:00000 2026:333:01000 ns                  0.0000\n",sats[i]);
        fprintf(fp," OSB       G%02d           L5I       2026:333:00000 2026:333:01000 ns                  0.0000\n",sats[i]);
    }
    fprintf(fp,"-BIAS/SOLUTION\n");
    fclose(fp);
    assert(readdcb(bia_path,&nav,NULL)==1);

    prcopt_t opt=prcopt_default;
    opt.mode=PMODE_PPP_KINEMA;
    opt.nf=3;
    opt.dynamics=0;
    opt.sateph=EPHOPT_BRDC;
    opt.ionoopt=IONOOPT_EST;
    opt.tropopt=TROPOPT_EST;
    opt.navsys=SYS_GPS;
    opt.modear=ARMODE_CONT;
    opt.posopt[0]=opt.posopt[1]=0;
    opt.minfixsats=4;
    opt.thresar[0]=2.5;
    rtk.opt=opt;
    rtk.nx=rtk.na=pppnx(&opt);
    xp=zeros(rtk.nx,1);
    Pp=zeros(rtk.nx,rtk.nx);
    for (i=0;i<rtk.nx;i++) Pp[i+i*rtk.nx]=0.01;

    int nr=3+NSYS+1+MAXSAT+NSYS; /* NP=3, NC=NSYS, NT=1, NI=MAXSAT, ND=NSYS */
    for (i=0;i<n;i++) {
        int s=sats[i];
        int n2=n1_true[i]-nwl_true[i];
        int n3=n2-newl_true[i];
        obs[i].time=t0; obs[i].sat=s; obs[i].rcv=1;
        obs[i].code[0]=CODE_L1C; obs[i].code[1]=CODE_L2W; obs[i].code[2]=CODE_L5Q;
        obs[i].SNR[0]=obs[i].SNR[1]=obs[i].SNR[2]=(uint16_t)(45.0/0.001);
        obs[i].P[0]=r+stec;
        obs[i].P[1]=r+stec*((FREQL1/FREQL2)*(FREQL1/FREQL2));
        obs[i].P[2]=r+stec*((FREQL1/FREQL5)*(FREQL1/FREQL5));
        obs[i].L[0]=(r-stec)/lam1+(double)n1_true[i]+0.02;
        obs[i].L[1]=(r-stec*((FREQL1/FREQL2)*(FREQL1/FREQL2)))/lam2+(double)n2+0.02;
        obs[i].L[2]=(r-stec*((FREQL1/FREQL5)*(FREQL1/FREQL5)))/lam3+(double)n3+0.02;
        azel[2*i]=0.5*i;
        azel[2*i+1]=(25.0+10.0*i)*D2R;
        rtk.ssat[s-1].vs=1;
        rtk.ssat[s-1].vsat[0]=1;
        rtk.ssat[s-1].lock[0]=5;
        int k0=nr+(s-1),k1=nr+MAXSAT+(s-1),k2=nr+2*MAXSAT+(s-1);
        xp[k0]=lam1*(n1_true[i]+0.04*(i%2?1:-1));
        xp[k1]=lam2*(n2      -0.04*(i%2?1:-1));
        xp[k2]=lam3*(n3      +0.03*(i%2?1:-1));
        Pp[k0+k0*rtk.nx]=0.0016;
        Pp[k1+k1*rtk.nx]=0.0016;
        Pp[k2+k2*rtk.nx]=0.0016;
    }
    int nfix=ppp_ar(&rtk,obs,n,exc,&nav,azel,xp,Pp);
    assert(nfix==5);
    int ref=sats[n-1];
    int kr0=nr+(ref-1),kr1=nr+MAXSAT+(ref-1),kr2=nr+2*MAXSAT+(ref-1);
    for (i=0;i<n-1;i++) {
        int s=sats[i];
        int ks0=nr+(s-1),ks1=nr+MAXSAT+(s-1),ks2=nr+2*MAXSAT+(s-1);
        int n2_s=n1_true[i]-nwl_true[i], n2_r=n1_true[n-1]-nwl_true[n-1];
        int n3_s=n2_s-newl_true[i], n3_r=n2_r-newl_true[n-1];
        assert(fabs((xp[ks0]-xp[kr0])-lam1*(n1_true[i]-n1_true[n-1]))<0.005);
        assert(fabs((xp[ks1]-xp[kr1])-lam2*(n2_s-n2_r))<0.005);
        assert(fabs((xp[ks2]-xp[kr2])-lam3*(n3_s-n3_r))<0.005);
        assert(rtk.ssat[s-1].fix[0]==2&&rtk.ssat[s-1].fix[1]==2&&rtk.ssat[s-1].fix[2]==2);
    }

    free(xp); free(Pp);
    freenav(&nav,0xFF);
    remove(bia_path);
    printf("%s utest6 : OK\n",__FILE__);
}
int main(void)
{
    utest1();
    utest2();
    utest3();
    utest4();
    utest5();
    utest6();
    return 0;
}
