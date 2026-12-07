/*------------------------------------------------------------------------------
* preceph.c : precise ephemeris and clock functions
*
*          Copyright (C) 2007-2020 by T.TAKASU, All rights reserved.
*
* references :
*     [1] S.Hilla, The Extended Standard Product 3 Orbit Format (SP3-c),
*         12 February, 2007
*     [2] J.Ray, W.Gurtner, RINEX Extensions to Handle Clock Information,
*         27 August, 1998
*     [3] D.D.McCarthy, IERS Technical Note 21, IERS Conventions 1996, July 1996
*     [4] D.A.Vallado, Fundamentals of Astrodynamics and Applications 2nd ed,
*         Space Technology Library, 2004
*     [5] S.Hilla, The Extended Standard Product 3 Orbit Format (SP3-d),
*         February 21, 2016
*
* version : $Revision: 1.1 $ $Date: 2008/07/17 21:48:06 $
* history : 2009/01/18 1.0  new
*           2009/01/31 1.1  fix bug on numerical error to read sp3a ephemeris
*           2009/05/15 1.2  support glonass,galileo,qzs
*           2009/12/11 1.3  support wild-card expansion of file path
*           2010/07/21 1.4  added api:
*                               eci2ecef(),sunmoonpos(),peph2pos(),satantoff(),
*                               readdcb()
*                           changed api:
*                               readsp3()
*                           deleted api:
*                               eph2posp()
*           2010/09/09 1.5  fix problem when precise clock outage
*           2011/01/23 1.6  support qzss satellite code
*           2011/09/12 1.7  fix problem on precise clock outage
*                           move sunmmonpos() to rtkcmn.c
*           2011/12/01 1.8  modify api readsp3()
*                           precede later ephemeris if ephemeris is NULL
*                           move eci2ecef() to rtkcmn.c
*           2013/05/08 1.9  fix bug on computing std-dev of precise clocks
*           2013/11/20 1.10 modify option for api readsp3()
*           2014/04/03 1.11 accept extension including sp3,eph,SP3,EPH
*           2014/05/23 1.12 add function to read sp3 velocity records
*                           change api: satantoff()
*           2014/08/31 1.13 add member cov and vco in peph_t sturct
*           2014/10/13 1.14 fix bug on clock error variance in peph2pos()
*           2015/05/10 1.15 add api readfcb()
*                           modify api readdcb()
*           2017/04/11 1.16 fix bug on antenna offset correction in peph2pos()
*           2020/11/30 1.17 support SP3-d [5] to accept more than 85 satellites
*                           support NavIC/IRNSS in API peph2pos()
*                           LC defined GPS/QZS L1-L2, GLO G1-G2, GAL E1-E5b,
*                            BDS B1I-B2I and IRN L5-S for API satantoff()
*                           fix bug on reading SP3 file extension
*-----------------------------------------------------------------------------*/
#include "rtklib.h"

#define SQR(x)      ((x)*(x))

#define NMAX        10              /* order of polynomial interpolation */
#define MAXDTE      900.0           /* max time difference to ephem time (s) */
#define EXTERR_CLK  0.4E-3          /* extrapolation error for clock (m/s) */
#define EXTERR_EPH  5E-7            /* extrapolation error for ephem (m/s^2) */
#define MAX_BIAS_SYS 6              /* # of constellations supported */

/* table to translate code to code bias table index  */
static int8_t code_bias_ix[MAX_BIAS_SYS][MAXCODE];
/* initialize code bias lookup table -------------------------------------------
*       -1 = code not supported
*        0 = reference code (0 bias)
*        1-3 = table index for code
* ----------------------------------------------------------------------------*/
static void init_bias_ix(void) {
    int i,j;

    for (i=0;i<MAX_BIAS_SYS;i++) for (j=0;j<MAXCODE;j++)
        code_bias_ix[i][j]=-1;

    /* GPS */
    code_bias_ix[0][CODE_L1W]=0;
    code_bias_ix[0][CODE_L1C]=1;
    code_bias_ix[0][CODE_L1L]=2;
    code_bias_ix[0][CODE_L1X]=3;
    code_bias_ix[0][CODE_L2W]=0;
    code_bias_ix[0][CODE_L2L]=1;
    code_bias_ix[0][CODE_L2S]=2;
    code_bias_ix[0][CODE_L2X]=3;
    /* GLONASS */
    code_bias_ix[1][CODE_L1P]=0;
    code_bias_ix[1][CODE_L1C]=1;
    code_bias_ix[1][CODE_L2P]=0;
    code_bias_ix[1][CODE_L2C]=1;
    /* Galileo */
    code_bias_ix[2][CODE_L1C]=0;
    code_bias_ix[2][CODE_L1X]=1;
    code_bias_ix[2][CODE_L5Q]=0;
    code_bias_ix[2][CODE_L5I]=1;
    code_bias_ix[2][CODE_L5X]=2;
    code_bias_ix[2][CODE_L7Q]=0;
    code_bias_ix[2][CODE_L7I]=1;
    code_bias_ix[2][CODE_L7X]=2;
    /* Beidou */
    code_bias_ix[3][CODE_L2I]=0;
    code_bias_ix[3][CODE_L6I]=0;
}

/* satellite code to satellite system ----------------------------------------*/
static int code2sys(char code)
{
    if (code=='G'||code==' ') return SYS_GPS;
    if (code=='R') return SYS_GLO;
    if (code=='E') return SYS_GAL; /* SP3-d */
    if (code=='J') return SYS_QZS; /* SP3-d */
    if (code=='C') return SYS_CMP; /* SP3-d */
    if (code=='I') return SYS_IRN; /* SP3-d */
    if (code=='L') return SYS_LEO; /* SP3-d */
    return SYS_NONE;
}
/* read SP3 header -----------------------------------------------------------*/
static int readsp3h(FILE *fp, gtime_t *time, char *type, int *sats,
                    double *bfact, char *tsys)
{
    int i=0,j,k=0,ns=0,nl=5,sys,prn;
    char buff[1024];

    trace(3,"readsp3h:\n");

    /* TODO: Still using b33 code due to issues with b34 */
    while (fgets(buff,sizeof(buff),fp)) {

        if (buff[0]=='#'&&(buff[1]=='c'||buff[1]=='d')) {
            *type=buff[2];
            if (str2time(buff,3,28,time)) return 0;
        }
        else if (buff[0]=='+'&&buff[1]==' ') {
            if (i==2) {
                ns=(int)str2num(buff,3,3);
                if (ns>85) nl=ns/17+(ns%17!=0);
            }
            for (j=0;j<17&&k<ns;j++) {
                sys=code2sys(buff[9+3*j]);
                prn=(int)str2num(buff,10+3*j,2);
                if (k<MAXSAT) sats[k++]=satno(sys,prn);
            }
        }
        else if (i==2*nl+2) {/* %c */
            memcpy(tsys,buff+9,3); tsys[3]='\0';
        }
        else if (i==2*nl+4) {/* %f */
            bfact[0]=str2num(buff, 3,10);
            bfact[1]=str2num(buff,14,12);
        }
        else if (i==2*nl+7){
            break; /* at end of header */
        }
        i=i+1; /* line counter */
    }
    return ns;
}
/* add precise ephemeris -----------------------------------------------------*/
static int addpeph(nav_t *nav, peph_t *peph)
{
    peph_t *nav_peph;

    if (nav->ne>=nav->nemax) {
        nav->nemax += nav->nemax < 4 ? 1 : nav->nemax / 4;
        if (!(nav_peph=(peph_t *)realloc(nav->peph,sizeof(peph_t)*nav->nemax))) {
            trace(1,"readsp3b malloc error n=%d\n",nav->nemax);
            free(nav->peph); nav->peph=NULL; nav->ne=nav->nemax=0;
            return 0;
        }
        nav->peph=nav_peph;
    }
    nav->peph[nav->ne++]=*peph;
    return 1;
}
/* read SP3 body -------------------------------------------------------------*/
static void readsp3b(FILE *fp, char type, int *sats, int ns, double *bfact,
                     char *tsys, int index, int opt, nav_t *nav)
{
    (void)sats;
    peph_t peph;
    gtime_t time;
    double val,std,base;
    int i,j,sat,sys,prn,n=ns*(type=='P'?1:2),pred_o,pred_c,v;
    char buff[1024];

    trace(3,"readsp3b: type=%c ns=%d index=%d opt=%d\n",type,ns,index,opt);

    while (fgets(buff,sizeof(buff),fp)) {

        if (!strncmp(buff,"EOF",3)) break;

        if (buff[0] == '/' && buff[1] == '*') continue; // Comment.

        if (buff[0]!='*'||str2time(buff,3,28,&time)) {
            trace(2,"sp3 invalid epoch %31.31s\n",buff);
            continue;
        }
        if (!strcmp(tsys,"UTC")) time=utc2gpst(time); /* utc->gpst */
        peph.time =time;
        peph.index=index;

        for (i=0;i<MAXSAT;i++) {
            for (j=0;j<4;j++) {
                peph.pos[i][j]=0.0;
                peph.std[i][j]=0.0f;
                peph.vel[i][j]=0.0;
                peph.vst[i][j]=0.0f;
            }
            for (j=0;j<3;j++) {
                peph.cov[i][j]=0.0f;
                peph.vco[i][j]=0.0f;
            }
        }
        for (i=pred_o=pred_c=v=0;i<n&&fgets(buff,sizeof(buff),fp);i++) {

            if (strlen(buff)<4||(buff[0]!='P'&&buff[0]!='V')) continue;

            sys=buff[1]==' '?SYS_GPS:code2sys(buff[1]);
            prn=(int)str2num(buff,2,2);
            if      (sys==SYS_SBS) prn+=100;
            else if (sys==SYS_QZS) prn+=192; /* extension to sp3-c */

            if (!(sat=satno(sys,prn))) continue;

            if (buff[0]=='P') {
                pred_c=strlen(buff)>=76&&buff[75]=='P';
                pred_o=strlen(buff)>=80&&buff[79]=='P';
            }
            for (j=0;j<4;j++) {

                /* read option for predicted value */
                if (j< 3&&(opt&1)&& pred_o) continue;
                if (j< 3&&(opt&2)&&!pred_o) continue;
                if (j==3&&(opt&1)&& pred_c) continue;
                if (j==3&&(opt&2)&&!pred_c) continue;

                val=str2num(buff, 4+j*14,14);
                std=str2num(buff,61+j* 3,j<3?2:3);

                if (buff[0]=='P') { /* position */
                    if (val!=0.0&&fabs(val-999999.999999)>=1E-6) {
                        peph.pos[sat-1][j]=val*(j<3?1000.0:1E-6);
                        v=1; /* valid epoch */
                    }
                    if ((base=bfact[j<3?0:1])>0.0&&std>0.0) {
                        peph.std[sat-1][j]=(float)(pow(base,std)*(j<3?1E-3:1E-12));
                    }
                }
                else if (v) { /* velocity */
                    if (val!=0.0&&fabs(val-999999.999999)>=1E-6) {
                        peph.vel[sat-1][j]=val*(j<3?0.1:1E-10);
                    }
                    if ((base=bfact[j<3?0:1])>0.0&&std>0.0) {
                        peph.vst[sat-1][j]=(float)(pow(base,std)*(j<3?1E-7:1E-16));
                    }
                }
            }
        }
        if (v) {
            if (!addpeph(nav,&peph)) return;
        }
    }
}
/* compare precise ephemeris -------------------------------------------------*/
static int cmppeph(const void *p1, const void *p2)
{
    peph_t *q1=(peph_t *)p1,*q2=(peph_t *)p2;
    double tt=timediff(q1->time,q2->time);
    return tt<-1E-9?-1:(tt>1E-9?1:q1->index-q2->index);
}
/* combine precise ephemeris -------------------------------------------------*/
static void combpeph(nav_t *nav, int opt)
{
    int i,j,k,m;

    trace(3,"combpeph: ne=%d\n",nav->ne);

    qsort(nav->peph,nav->ne,sizeof(peph_t),cmppeph);

    if (opt&4) return;

    for (i=0,j=1;j<nav->ne;j++) {

        if (fabs(timediff(nav->peph[i].time,nav->peph[j].time))<1E-9) {

            for (k=0;k<MAXSAT;k++) {
                if (norm(nav->peph[j].pos[k],4)<=0.0) continue;
                for (m=0;m<4;m++) nav->peph[i].pos[k][m]=nav->peph[j].pos[k][m];
                for (m=0;m<4;m++) nav->peph[i].std[k][m]=nav->peph[j].std[k][m];
                for (m=0;m<4;m++) nav->peph[i].vel[k][m]=nav->peph[j].vel[k][m];
                for (m=0;m<4;m++) nav->peph[i].vst[k][m]=nav->peph[j].vst[k][m];
            }
        }
        else if (++i<j) nav->peph[i]=nav->peph[j];
    }
    nav->ne=i+1;

    trace(4,"combpeph: ne=%d\n",nav->ne);
}
/* read sp3 precise ephemeris file ---------------------------------------------
* read sp3 precise ephemeris/clock files and set them to navigation data
* args   : char   *file       I   sp3-c precise ephemeris file
*                                 (wild-card * is expanded)
*          nav_t  *nav        IO  navigation data
*          int    opt         I   options (1: only observed + 2: only predicted +
*                                 4: not combined)
* return : none
* notes  : see ref [1]
*          precise ephemeris is appended and combined
*          nav->peph and nav->ne must by properly initialized before calling the
*          function
*          only files with extensions of .sp3, .SP3, .eph* and .EPH* are read
*-----------------------------------------------------------------------------*/
extern void readsp3(const char *file, nav_t *nav, int opt)
{
    FILE *fp;
    gtime_t time={0};
    double bfact[2]={0};
    int i,j,n,ns,sats[MAXSAT]={0};
    char *efiles[MAXEXFILE],*ext,type=' ',tsys[4]="";

    trace(3,"readpephs: file=%s\n",file);

    for (i=0;i<MAXEXFILE;i++) {
        if (!(efiles[i]=(char *)malloc(1024))) {
            for (i--;i>=0;i--) free(efiles[i]);
            return;
        }
    }
    /* expand wild card in file path */
    n=expath(file,efiles,MAXEXFILE);

    for (i=j=0;i<n;i++) {
        if (!(ext=strrchr(efiles[i],'.'))) continue;

        if (!strstr(ext,".sp3")&&!strstr(ext,".SP3")&&
            !strstr(ext,".eph")&&!strstr(ext,".EPH")) continue;

        if (!(fp=fopen(efiles[i],"r"))) {
            trace(2,"sp3 file open error %s\n",efiles[i]);
            continue;
        }
        /* read sp3 header */
        ns=readsp3h(fp,&time,&type,sats,bfact,tsys);

        /* read sp3 body */
        readsp3b(fp,type,sats,ns,bfact,tsys,j++,opt,nav);

        fclose(fp);
    }
    for (i=0;i<MAXEXFILE;i++) free(efiles[i]);

    /* combine precise ephemeris */
    if (nav->ne>0) combpeph(nav,opt);
}
/* read satellite antenna parameters -------------------------------------------
* read satellite antenna parameters
* args   : char   *file       I   antenna parameter file
*          gtime_t time       I   time
*          nav_t  *nav        IO  navigation data
* return : status (1:ok,0:error)
* notes  : only support antex format for the antenna parameter file
*-----------------------------------------------------------------------------*/
extern int readsap(const char *file, const gtime_t time, nav_t *nav) {
  char tstr[40];
  trace(3, "readsap : file=%s time=%s\n", file, time2str(time, tstr, 0));

  pcvs_t pcvs = {0};
  if (!readpcv(file, &pcvs)) return 0;

  for (int i = 0; i < MAXSAT; i++) {
    pcv_t *pcv = searchpcv(i + 1, "", time, &pcvs);
    if (pcv)
      nav->pcvs[i] = *pcv;
    else {
      pcv_t pcv0 = {0};
      nav->pcvs[i] = pcv0;
    }
  }
  free_pcvs(&pcvs);
  return 1;
}
/* read DCB parameters from DCB file -------------------------------------------
*    - supports satellite biases
*-----------------------------------------------------------------------------*/
static int readdcbf(const char *file, nav_t *nav, const sta_t *sta)
{
    FILE *fp;
    double cbias;
    char buff[256],str1[32],str2[32]="";
    int sat,type=0;

    trace(3,"readdcbf: file=%s\n",file);

    if (!(fp=fopen(file,"r"))) {
        trace(2,"dcb parameters file open error: %s\n",file);
        return 0;
    }
    while (fgets(buff,sizeof(buff),fp)) {

        if      (strstr(buff,"DIFFERENTIAL (P1-C1) CODE BIASES")) type=1;
        else if (strstr(buff,"DIFFERENTIAL (P2-C2) CODE BIASES")) type=2;

        str2[0]='\0';
        if (!type||sscanf(buff,"%31s %31s",str1,str2)<1) continue;

        if ((cbias=str2num(buff,26,9))==0.0) continue;

        if (sta&&(!strcmp(str1,"G")||!strcmp(str1,"R"))) { /* receiver DCB */
#ifdef RTK_DISABLED
            /* Receiver DCBs never used in RTKLIB so remove support */
            for (i=0;i<MAXRCV;i++) {
                if (!strcmp(sta[i].name,str2)) break;
            }
            if (i<MAXRCV) {
                j=!strcmp(str1,"G")?0:1;
                nav->rbias[i][j][type-1]=cbias*1E-9*CLIGHT; /* ns -> m */
            }
#endif
        }
        else if ((sat=satid2no(str1))) { /* satellite dcb */
            nav->cbias[sat-1][type-1][0]=-cbias*1E-9*CLIGHT; /* ns -> m */
        }
    }
    fclose(fp);

    return 1;
}
/* satellite system to index */
static int sys2ix(int sys)
{
    switch (sys) {
        case SYS_GPS: return 0;
        case SYS_SBS: return 0;
        case SYS_GLO: return 1;
        case SYS_GAL: return 2;
        case SYS_CMP: return 3;
        case SYS_QZS: return 4;
        case SYS_IRN: return 5;
    }
    return -1;
}
/* lookup code bias from table ----------------
*       return 0 if not found
*       mode:  0=DCB or pseudo-DCB
*              1=OSB or pseudo-OSB
* ----------------------------------------------------------------------------*/
extern double code2bias(const nav_t *nav, int sys, int sat, int code, int mode) {
    int sys_ix,frq_ix,code_ix;
    double bias=0;

    if (code <= CODE_NONE) return 0;
    sys_ix=sys2ix(sys);
    frq_ix=code2idx(sys,code);
    if (sys_ix >= 0 && sys_ix < MAX_BIAS_SYS && frq_ix >= 0 && sat <= MAXSAT) {
        code_ix = code_bias_ix[sys_ix][code];
        if (code_ix < 0) return 0;
        bias=nav->cbias[sat-1][frq_ix][code_ix];  // absolute bias
        if (mode==0)
            bias-=nav->cbias[sat-1][frq_ix][0];  // difference with reference
    }
    return bias;
}
/* parse SINEX BIAS timestamp (YYYY:DOY:SSSSS or YY:DOY:SSSSS) ------------*/
static int parse_biastime(const char *s, gtime_t *time)
{
    int yr=0,doy=0;
    double sec=0.0,ep[6]={2000,1,1,0,0,0};

    if (sscanf(s,"%d:%d:%lf",&yr,&doy,&sec)<3||doy<=0) return 0;
    if (yr<100) yr+=(yr<80)?2000:1900;
    ep[0]=(double)yr;
    *time=timeadd(epoch2time(ep),(doy-1)*86400.0+sec);
    return 1;
}
/* compare OSB item for sorting/searching -----------------------------------*/
static uint32_t osbi_key(const osbi_t *a)
{
    return ((uint32_t)a->type<<24)|((uint32_t)a->sat<<8)|(uint32_t)a->code;
}
static int cmp_osbi(const void *p1, const void *p2)
{
    uint32_t k1=osbi_key((const osbi_t *)p1);
    uint32_t k2=osbi_key((const osbi_t *)p2);
    return k1<k2?-1:(k1>k2?1:0);
}
static int cmp_osb_ep(const void *p1, const void *p2)
{
    const osb_t *a=(const osb_t *)p1,*b=(const osb_t *)p2;
    double dt=timediff(a->ts,b->ts);
    if (fabs(dt)>1E-3) return dt<0.0?-1:1;
    dt=timediff(a->te,b->te);
    return fabs(dt)<=1E-3?0:(dt<0.0?-1:1);
}
/* add static OSB entry ------------------------------------------------------*/
static int add_osb_static(nav_t *nav, uint16_t sat, uint8_t code,
                          uint8_t type, float bias)
{
    osbi_t *p;
    int nmax;

    if (nav->nosbs>=nav->nosbsmax) {
        nmax=nav->nosbsmax<=0?256:nav->nosbsmax*2;
        if (!(p=(osbi_t *)realloc(nav->osbs,sizeof(osbi_t)*nmax))) return 0;
        nav->osbs=p;
        nav->nosbsmax=nmax;
    }
    p=nav->osbs+nav->nosbs++;
    p->sat=sat;
    p->code=code;
    p->type=type;
    p->bias=bias;
    return 1;
}
/* add time-varying OSB entry ------------------------------------------------*/
static int add_osb_dyn(nav_t *nav, gtime_t ts, gtime_t te, uint16_t sat,
                       uint8_t code, uint8_t type, float bias)
{
    osb_t *ep;
    osbi_t *it;
    int nmax;

    if (nav->no==0||fabs(timediff(ts,nav->osb[nav->no-1].ts))>1.0||
        fabs(timediff(te,nav->osb[nav->no-1].te))>1.0) {
        if (nav->no>=nav->nomax) {
            nmax=nav->nomax<=0?256:nav->nomax*2;
            if (!(ep=(osb_t *)realloc(nav->osb,sizeof(osb_t)*nmax))) return 0;
            nav->osb=ep;
            nav->nomax=nmax;
        }
        ep=nav->osb+nav->no++;
        ep->ts=ts;
        ep->te=te;
        ep->idx=nav->ni;
        ep->num=0;
    }
    if (nav->ni>=nav->nimax) {
        nmax=nav->nimax<=0?16384:nav->nimax*2;
        if (!(it=(osbi_t *)realloc(nav->osbi,sizeof(osbi_t)*nmax))) return 0;
        nav->osbi=it;
        nav->nimax=nmax;
    }
    it=nav->osbi+nav->ni++;
    it->sat=sat;
    it->code=code;
    it->type=type;
    it->bias=bias;
    nav->osb[nav->no-1].num++;
    return 1;
}
/* lookup single item in sorted osbi_t array ---------------------------------*/
static int find_osb_item(const osbi_t *items, int num, int sat, uint8_t code,
                         uint8_t type, double *bias)
{
    int lo=0,hi=num-1,mid;
    uint32_t key=((uint32_t)type<<24)|((uint32_t)sat<<8)|(uint32_t)code,mk;

    while (lo<=hi) {
        mid=(lo+hi)/2;
        mk=osbi_key(items+mid);
        if (mk<key) lo=mid+1;
        else if (mk>key) hi=mid-1;
        else {
            *bias=(double)items[mid].bias;
            return 1;
        }
    }
    return 0;
}
/* candidate fallback codes for same-system, same-frequency lookup -----------*/
static int osb_fallback_codes(int sys, int frq, uint8_t code, uint8_t *cand)
{
    static const uint8_t gps_l1[]={CODE_L1C,CODE_L1W,CODE_L1X,CODE_L1L,CODE_L1S,0};
    static const uint8_t gps_l2[]={CODE_L2W,CODE_L2X,CODE_L2L,CODE_L2S,CODE_L2C,CODE_L2P,0};
    static const uint8_t gps_l5[]={CODE_L5X,CODE_L5Q,CODE_L5I,0};
    static const uint8_t gal_e1[]={CODE_L1X,CODE_L1C,CODE_L1B,0};
    static const uint8_t gal_e5b[]={CODE_L7X,CODE_L7Q,CODE_L7I,0};
    static const uint8_t gal_e5a[]={CODE_L5X,CODE_L5Q,CODE_L5I,0};
    static const uint8_t gal_e6[]={CODE_L6X,CODE_L6C,CODE_L6B,0};
    static const uint8_t bds_b1i[]={CODE_L2I,CODE_L2Q,CODE_L2X,0};
    static const uint8_t bds_b2i[]={CODE_L7I,CODE_L7Z,CODE_L7Q,CODE_L7X,CODE_L7D,CODE_L7P,0};
    static const uint8_t bds_b2a[]={CODE_L5X,CODE_L5P,CODE_L5D,CODE_L5Q,CODE_L5I,0};
    static const uint8_t bds_b3[]={CODE_L6I,CODE_L6Q,CODE_L6X,0};
    static const uint8_t bds_b1c[]={CODE_L1X,CODE_L1P,CODE_L1D,CODE_L1C,0};
    static const uint8_t qzs_l1[]={CODE_L1C,CODE_L1X,CODE_L1L,CODE_L1S,0};
    static const uint8_t qzs_l2[]={CODE_L2X,CODE_L2L,CODE_L2S,0};
    static const uint8_t qzs_l5[]={CODE_L5X,CODE_L5Q,CODE_L5I,0};
    const uint8_t *list=NULL;
    int i,n=0;

    cand[n++]=code;
    if      (sys==SYS_GPS) list=frq==0?gps_l1:(frq==1?gps_l2:(frq==2?gps_l5:NULL));
    else if (sys==SYS_GAL) list=frq==0?gal_e1:(frq==1?gal_e5b:(frq==2?gal_e5a:(frq==3?gal_e6:NULL)));
    else if (sys==SYS_CMP) list=frq==0?bds_b1i:(frq==1?bds_b3:(frq==2?bds_b1c:(frq==3?bds_b2a:(frq==4?bds_b2i:NULL))));
    else if (sys==SYS_QZS) list=frq==0?qzs_l1:(frq==1?qzs_l2:(frq==2?qzs_l5:NULL));
    if (list) {
        for (i=0;list[i];i++) {
            if (list[i]!=code) cand[n++]=list[i];
        }
    }
    return n;
}
/* lookup OSB bias in time-varying epoch bucket k (handles identical ts) -----*/
static int find_osb_epoch(const nav_t *nav, int k, int sat, uint8_t code,
                          uint8_t type, double *bias)
{
    int j;
    for (j=k;j<nav->no&&fabs(timediff(nav->osb[j].ts,nav->osb[k].ts))<1.0;j++) {
        if (find_osb_item(nav->osbi+nav->osb[j].idx,nav->osb[j].num,
                          sat,code,type,bias)) return 1;
    }
    return 0;
}
/* read DCB/OSB parameters from BIA or BSX file ------------------------------
*    - supports static and time-varying satellite code & phase OSBs plus DSBs
*-----------------------------------------------------------------------------*/
static int readbiaf(const char *file, nav_t *nav)
{
    FILE *fp;
    gtime_t ts={0},te={0};
    double val,scale,freq;
    char buff[256],bias[4]="",prn[4]="",obs1[4]="",obs2[4]="",unit[8]="";
    int i,sat,sys_ix,frq_ix,code1,code2,bias_ix1,bias_ix2,sys,type,have_time;
    int start_no=nav->no;

    trace(3,"readbiaf: file=%s\n",file);

    if (!(fp=fopen(file,"r"))) {
        trace(2,"BIA/BSX parameters file open error: %s\n",file);
        return 0;
    }
    while (fgets(buff,sizeof(buff),fp)) {
        if ((int)strlen(buff)<80) continue;
        if (buff[0]!=' '||
            (strncmp(buff+1,"OSB ",4)!=0&&strncmp(buff+1,"DSB ",4)!=0)) continue;
        /* skip station biases where PRN is blank */
        strncpy(bias, buff+1,  3); bias[3] ='\0';
        strncpy(prn,  buff+11, 3); prn[3]  ='\0';
        if ((sat=satid2no(prn))<=0) continue;
        /* skip station-specific lines if STATION field non-blank */
        if (buff[15]!=' ') continue;

        strncpy(obs1, buff+25, 3); obs1[3] ='\0';
        strncpy(obs2, buff+30, 3); obs2[3] ='\0';
        if (obs1[0]!='C'&&obs1[0]!='L') continue;
        if (sscanf(buff+69,"%lf",&val)!=1) continue;

        type=(obs1[0]=='L')?1:0;
        sys=satsys(sat,NULL);
        if (!(code1=obs2code(&obs1[1]))) continue;

        strncpy(unit,buff+65,4); unit[4]='\0';
        if (strstr(unit,"cyc")) {
            freq=sat2freq(sat,(uint8_t)code1,nav);
            if (freq<=0.0) continue;
            scale=CLIGHT/freq;
        }
        else {
            scale=1E-9*CLIGHT; /* ns -> m */
        }

        if (strcmp(bias,"OSB")==0) {
            have_time=parse_biastime(buff+35,&ts)&&parse_biastime(buff+50,&te);
            if (have_time&&timediff(te,ts)<=7200.0) {
                if (!add_osb_dyn(nav,ts,te,(uint16_t)sat,(uint8_t)code1,
                                 (uint8_t)type,(float)(val*scale))) break;
            }
            else {
                if (!add_osb_static(nav,(uint16_t)sat,(uint8_t)code1,
                                    (uint8_t)type,(float)(val*scale))) break;
            }
            /* keep nav->cbias populated for SPP / legacy callers */
            if (type==0&&val!=0.0) {
                sys_ix=sys2ix(sys);
                frq_ix=code2idx(sys,(uint8_t)code1);
                if (sys_ix>=0&&sys_ix<MAX_BIAS_SYS&&frq_ix>=0&&frq_ix<NFREQ) {
                    bias_ix1=code_bias_ix[sys_ix][code1];
                    if (bias_ix1>=0&&nav->cbias[sat-1][frq_ix][bias_ix1]==0.0) {
                        nav->cbias[sat-1][frq_ix][bias_ix1]=val*scale;
                    }
                }
            }
        }
        else if (strcmp(bias,"DSB")==0&&type==0&&val!=0.0) {
            if (obs2[0]==' ') {
                strncpy(obs2,buff+29,3); obs2[3]='\0';
            }
            if (obs1[1]!=obs2[1]) continue;
            if (!(code2=obs2code(&obs2[1]))) continue;
            sys_ix=sys2ix(sys);
            if (sys_ix<0||sys_ix>=MAX_BIAS_SYS) continue;
            if ((frq_ix=code2idx(sys,(uint8_t)code1))<0) continue;
            if ((bias_ix1=code_bias_ix[sys_ix][code1])<0) continue;
            if ((bias_ix2=code_bias_ix[sys_ix][code2])<0) continue;
            if (bias_ix1==0)
                nav->cbias[sat-1][frq_ix][bias_ix2]=-val*scale;
            else if (bias_ix2==0)
                nav->cbias[sat-1][frq_ix][bias_ix1]=val*scale;
        }
    }
    fclose(fp);

    /* sort epoch table and items inside newly added epochs for O(log N) lookup */
    for (i=start_no;i<nav->no;i++) {
        if (nav->osb[i].num>1) {
            qsort(nav->osbi+nav->osb[i].idx,nav->osb[i].num,sizeof(osbi_t),cmp_osbi);
        }
    }
    if (nav->no>1) {
        qsort(nav->osb,nav->no,sizeof(osb_t),cmp_osb_ep);
    }
    if (nav->nosbs>1) {
        qsort(nav->osbs,nav->nosbs,sizeof(osbi_t),cmp_osbi);
    }
    trace(2,"readbiaf: dyn_ep=%d dyn_items=%d static_items=%d\n",
          nav->no,nav->ni,nav->nosbs);
    return 1;
}
/* read DCB parameters ---------------------------------------------------------
* read differential code bias (DCB) parameters
* args   : char   *file       I   DCB parameters file (wild-card * expanded)
*          nav_t  *nav        IO  navigation data
*          sta_t  *sta        I   station info data to import receiver DCB
*                                 (NULL: no use)
* return : status (1:ok,0:error)
* notes  : supports DCB, BIA, and BSX file formats
         : currently only support P1-P2, P1-C1 bias in DCB file
         : currently only supports satellite biases in BIA/BSX files
*-----------------------------------------------------------------------------*/
extern int readdcb(const char *file, nav_t *nav, const sta_t *sta)
{
    int i,j,k,n,dcb_ok=0;
    char *efiles[MAXEXFILE]={0};

    trace(3,"readdcb : file=%s\n",file);

    init_bias_ix(); /* init translation table from code to table column */

    for (i=0;i<MAXSAT;i++) for (j=0;j<NFREQ;j++) for (k=0;k<MAX_CODE_BIASES;k++) {
        nav->cbias[i][j][k]=0.0;
    }
    for (i=0;i<MAXEXFILE;i++) {
        if (!(efiles[i]=(char *)malloc(1024))) {
            for (i--;i>=0;i--) free(efiles[i]);
            return 0;
        }
    }
    n=expath(file,efiles,MAXEXFILE);

    for (i=0;i<n;i++) {
        if (strstr(efiles[i],".BIA")||strstr(efiles[i],".bia")||
            strstr(efiles[i],".BSX")||strstr(efiles[i],".bsx"))
            dcb_ok=readbiaf(efiles[i],nav);
        else if (strstr(efiles[i],".DCB")||strstr(efiles[i],".dcb"))
            dcb_ok=readdcbf(efiles[i],nav,sta);
    }
    for (i=0;i<MAXEXFILE;i++) free(efiles[i]);

    return dcb_ok;
}
/* lookup satellite observable-specific signal bias (OSB) --------------------
* args   : nav_t  *nav        I   navigation data
*          gtime_t time       I   epoch time (GPST)
*          int    sat         I   satellite number
*          int    code        I   observation code (CODE_???)
*          int    mode        I   bias mode (0:code, 1:phase)
*          double *bias       O   bias value (m)
* return : status (1:found, 0:not found)
*-----------------------------------------------------------------------------*/
extern int osbbias(const nav_t *nav, gtime_t time, int sat, int code, int mode,
                   double *bias)
{
    uint8_t cand[16],type=(uint8_t)(mode?1:0);
    int i,nc,sys,frq,lo,hi,mid,k0,k1;
    double b0,b1,dt,span,alpha;

    *bias=0.0;
    if (!nav||sat<=0||sat>MAXSAT||code<=0) return 0;
    sys=satsys(sat,NULL);
    frq=code2idx(sys,(uint8_t)code);
    if (frq<0) return 0;
    nc=osb_fallback_codes(sys,frq,(uint8_t)code,cand);

    /* 1. time-varying OSB table */
    if (nav->no>0&&nav->osb&&nav->osbi) {
        lo=0; hi=nav->no-1;
        while (lo<hi) {
            mid=(lo+hi+1)/2;
            if (timediff(nav->osb[mid].ts,time)<=0.0) lo=mid;
            else hi=mid-1;
        }
        /* advance/backtrack across duplicate ts buckets so k0 is start of group */
        k0=lo;
        while (k0>0&&fabs(timediff(nav->osb[k0-1].ts,nav->osb[k0].ts))<1.0) k0--;

        if (timediff(time,nav->osb[k0].ts)>=-300.0&&
            timediff(time,nav->osb[k0].te)<=300.0) {
            k1=k0;
            while (k1<nav->no&&fabs(timediff(nav->osb[k1].ts,nav->osb[k0].ts))<1.0) k1++;

            dt=timediff(time,nav->osb[k0].ts);
            for (i=0;i<nc;i++) {
                if (find_osb_epoch(nav,k0,sat,cand[i],type,&b0)) {
                    /* linear interp between epochs only for high-rate phase inside span */
                    if (type==1&&dt>1E-3&&k1<nav->no&&
                        (span=timediff(nav->osb[k1].ts,nav->osb[k0].ts))>1.0&&
                        span<=300.0&&dt<=span+1E-3&&
                        find_osb_epoch(nav,k1,sat,cand[i],type,&b1)&&
                        fabs(b1-b0)<1.0) {
                        alpha=dt/span;
                        *bias=(1.0-alpha)*b0+alpha*b1;
                    }
                    else {
                        *bias=b0;
                    }
                    return 1;
                }
            }
        }
        /* if time is slightly before first epoch, check epoch 0 within 300s */
        if (k0==0&&fabs(timediff(time,nav->osb[0].ts))<=300.0) {
            for (i=0;i<nc;i++) {
                if (find_osb_epoch(nav,0,sat,cand[i],type,bias)) return 1;
            }
        }
    }

    /* 2. static daily/multi-day OSB table */
    if (nav->nosbs>0&&nav->osbs) {
        for (i=0;i<nc;i++) {
            if (find_osb_item(nav->osbs,nav->nosbs,sat,cand[i],type,bias)) return 1;
        }
    }
    return 0;
}
/* read single ORBEX attitude file -------------------------------------------*/
static int cmp_obx(const void *p1, const void *p2)
{
    double dt=timediff(((const obx_t *)p1)->time,((const obx_t *)p2)->time);
    return fabs(dt)<=1E-6?0:(dt<0.0?-1:1);
}
static int readobxf(const char *file, nav_t *nav)
{
    FILE *fp;
    gtime_t time={0};
    obx_t *p;
    double q0,q1,q2,q3,qn;
    char buff[256],prn[4]="";
    int in_data=0,ep_idx=-1,sat,nf,nmax,nread=0;

    trace(3,"readobxf: file=%s\n",file);

    if (!(fp=fopen(file,"r"))) {
        trace(2,"ORBEX file open error: %s\n",file);
        return 0;
    }
    while (fgets(buff,sizeof(buff),fp)) {
        if (strncmp(buff,"+EPHEMERIS/DATA",15)==0) {in_data=1; continue;}
        if (strncmp(buff,"-EPHEMERIS/DATA",15)==0) break;
        if (!in_data) continue;

        if (strncmp(buff,"## ",3)==0) {
            if (str2time(buff,3,28,&time)) continue;
            if (nav->nobx>0&&fabs(timediff(time,nav->obx[nav->nobx-1].time))<1E-3) {
                ep_idx=nav->nobx-1;
            }
            else {
                if (nav->nobx>=nav->nobxmax) {
                    nmax=nav->nobxmax<=0?512:nav->nobxmax*2;
                    if (!(p=(obx_t *)realloc(nav->obx,sizeof(obx_t)*nmax))) break;
                    nav->obx=p;
                    nav->nobxmax=nmax;
                }
                ep_idx=nav->nobx++;
                memset(nav->obx+ep_idx,0,sizeof(obx_t));
                nav->obx[ep_idx].time=time;
            }
        }
        else if (ep_idx>=0&&strncmp(buff," ATT ",5)==0) {
            strncpy(prn,buff+5,3); prn[3]='\0';
            if ((sat=satid2no(prn))<=0||sat>MAXSAT) continue;
            if (sscanf(buff+8,"%d %lf %lf %lf %lf",&nf,&q0,&q1,&q2,&q3)<5) continue;
            qn=sqrt(q0*q0+q1*q1+q2*q2+q3*q3);
            if (qn<=0.0) continue;
            nav->obx[ep_idx].q[sat-1][0]=(float)(q0/qn);
            nav->obx[ep_idx].q[sat-1][1]=(float)(q1/qn);
            nav->obx[ep_idx].q[sat-1][2]=(float)(q2/qn);
            nav->obx[ep_idx].q[sat-1][3]=(float)(q3/qn);
            nav->obx[ep_idx].valid[sat-1]=1;
            nread++;
        }
    }
    fclose(fp);
    if (nav->nobx>1) {
        qsort(nav->obx,nav->nobx,sizeof(obx_t),cmp_obx);
    }
    trace(2,"readobxf: epochs=%d att_records=%d\n",nav->nobx,nread);
    return nread>0;
}
/* read ORBEX satellite attitude file(s) -------------------------------------
* args   : char   *file       I   ORBEX file path (wild-card * expanded)
*          nav_t  *nav        IO  navigation data
* return : status (1:ok, 0:error)
*-----------------------------------------------------------------------------*/
extern int readobx(const char *file, nav_t *nav)
{
    int i,n,ok=0;
    char *efiles[MAXEXFILE]={0};

    trace(3,"readobx: file=%s\n",file);
    if (!file||!file[0]) return 0;

    for (i=0;i<MAXEXFILE;i++) {
        if (!(efiles[i]=(char *)malloc(1024))) {
            for (i--;i>=0;i--) free(efiles[i]);
            return 0;
        }
    }
    n=expath(file,efiles,MAXEXFILE);
    for (i=0;i<n;i++) {
        if (strstr(efiles[i],".OBX")||strstr(efiles[i],".obx")) {
            if (readobxf(efiles[i],nav)) ok=1;
        }
    }
    for (i=0;i<MAXEXFILE;i++) free(efiles[i]);
    return ok;
}
/* satellite body axes from ORBEX attitude quaternions (SLERP) ---------------
* args   : gtime_t time       I   epoch time (GPST)
*          int    sat         I   satellite number
*          nav_t  *nav        I   navigation data
*          double *exs,*eys,*ezs O satellite body frame unit vectors in ECEF
* return : status (1:ok, 0:unavailable)
*-----------------------------------------------------------------------------*/
extern int satquat(gtime_t time, int sat, const nav_t *nav, double *exs,
                   double *eys, double *ezs)
{
    int i,lo,hi,mid,k0=-1,k1=-1;
    double span,t,d,theta,sinth,w0,w1,q[4],qa[4],qb[4],qn;

    if (!nav||nav->nobx<=0||!nav->obx||sat<=0||sat>MAXSAT) return 0;

    lo=0; hi=nav->nobx-1;
    while (lo<hi) {
        mid=(lo+hi+1)/2;
        if (timediff(nav->obx[mid].time,time)<=0.0) lo=mid;
        else hi=mid-1;
    }
    if (nav->obx[lo].valid[sat-1]&&fabs(timediff(time,nav->obx[lo].time))<=900.0) k0=lo;
    if (lo+1<nav->nobx&&nav->obx[lo+1].valid[sat-1]&&
        fabs(timediff(nav->obx[lo+1].time,time))<=900.0) k1=lo+1;

    if (k0>=0&&k1>=0&&k0!=k1&&fabs(timediff(time,nav->obx[k0].time))>1E-3&&
        (span=timediff(nav->obx[k1].time,nav->obx[k0].time))>1E-3&&span<=900.0) {
        t=timediff(time,nav->obx[k0].time)/span;
        if (t<0.0) t=0.0; else if (t>1.0) t=1.0;
        for (i=0;i<4;i++) {
            qa[i]=nav->obx[k0].q[sat-1][i];
            qb[i]=nav->obx[k1].q[sat-1][i];
        }
        d=qa[0]*qb[0]+qa[1]*qb[1]+qa[2]*qb[2]+qa[3]*qb[3];
        if (d<0.0) {
            d=-d;
            for (i=0;i<4;i++) qb[i]=-qb[i];
        }
        if (d>0.9995) {
            w0=1.0-t; w1=t;
        }
        else {
            theta=acos(d);
            sinth=sin(theta);
            w0=sin((1.0-t)*theta)/sinth;
            w1=sin(t*theta)/sinth;
        }
        for (i=0;i<4;i++) q[i]=w0*qa[i]+w1*qb[i];
    }
    else if (k0>=0&&fabs(timediff(time,nav->obx[k0].time))<=300.0) {
        for (i=0;i<4;i++) q[i]=nav->obx[k0].q[sat-1][i];
    }
    else if (k1>=0&&fabs(timediff(nav->obx[k1].time,time))<=300.0) {
        for (i=0;i<4;i++) q[i]=nav->obx[k1].q[sat-1][i];
    }
    else {
        return 0;
    }

    qn=sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]+q[3]*q[3]);
    if (qn<=0.0) return 0;
    for (i=0;i<4;i++) q[i]/=qn;

    /* scalar-first quaternion (ITRF -> body): rotation matrix rows = body axes */
    if (exs) {
        exs[0]=q[0]*q[0]+q[1]*q[1]-q[2]*q[2]-q[3]*q[3];
        exs[1]=2.0*(q[1]*q[2]-q[0]*q[3]);
        exs[2]=2.0*(q[1]*q[3]+q[0]*q[2]);
    }
    if (eys) {
        eys[0]=2.0*(q[1]*q[2]+q[0]*q[3]);
        eys[1]=q[0]*q[0]-q[1]*q[1]+q[2]*q[2]-q[3]*q[3];
        eys[2]=2.0*(q[2]*q[3]-q[0]*q[1]);
    }
    if (ezs) {
        ezs[0]=2.0*(q[1]*q[3]-q[0]*q[2]);
        ezs[1]=2.0*(q[2]*q[3]+q[0]*q[1]);
        ezs[2]=q[0]*q[0]-q[1]*q[1]-q[2]*q[2]+q[3]*q[3];
    }
    return 1;
}
/* polynomial interpolation by Neville's algorithm ---------------------------*/
static double interppol(const double *x, double *y, int n)
{
    int i,j;

    for (j=1;j<n;j++) {
        for (i=0;i<n-j;i++) {
            y[i]=(x[i+j]*y[i]-x[i]*y[i+1])/(x[i+j]-x[i]);
        }
    }
    return y[0];
}
/* satellite position by precise ephemeris -----------------------------------*/
static int pephpos(gtime_t time, int sat, const nav_t *nav, double *rs,
                   double *dts, double *vare, double *varc)
{
    double t[NMAX+1],p[3][NMAX+1],c[2],*pos,std=0.0,s[3],sinl,cosl;
    int i,j,k,index;

    char tstr[40];
    trace(4,"pephpos : time=%s sat=%2d\n",time2str(time,tstr,3),sat);

    rs[0]=rs[1]=rs[2]=dts[0]=0.0;

    if (nav->ne<NMAX+1||
        timediff(time,nav->peph[0].time)<-MAXDTE||
        timediff(time,nav->peph[nav->ne-1].time)>MAXDTE) {
        trace(3,"no prec ephem %s sat=%2d\n",time2str(time,tstr,0),sat);
        return 0;
    }
    /* binary search */
    for (i=0,j=nav->ne-1;i<j;) {
        k=(i+j)/2;
        if (timediff(nav->peph[k].time,time)<0.0) i=k+1; else j=k;
    }
    index=i<=0?0:i-1;

    /* polynomial interpolation for orbit */
    i=index-(NMAX+1)/2;
    if (i<0) i=0; else if (i+NMAX>=nav->ne) i=nav->ne-NMAX-1;

    for (j=0;j<=NMAX;j++) {
        t[j]=timediff(nav->peph[i+j].time,time);
        if (norm(nav->peph[i+j].pos[sat-1],3)<=0.0) {
            trace(3,"prec ephem outage %s sat=%2d\n",time2str(time,tstr,0),sat);
            return 0;
        }
    }
    for (j=0;j<=NMAX;j++) {
        pos=nav->peph[i+j].pos[sat-1];
        /* correction for earth rotation ver.2.4.0 */
        sinl=sin(OMGE*t[j]);
        cosl=cos(OMGE*t[j]);
        p[0][j]=cosl*pos[0]-sinl*pos[1];
        p[1][j]=sinl*pos[0]+cosl*pos[1];
        p[2][j]=pos[2];
    }
    for (i=0;i<3;i++) {
        rs[i]=interppol(t,p[i],NMAX+1);
    }
    if (vare) {
        for (i=0;i<3;i++) s[i]=nav->peph[index].std[sat-1][i];
        std=norm(s,3);

        /* extrapolation error for orbit */
        if      (t[0   ]>0.0) std+=EXTERR_EPH*SQR(t[0   ])/2.0;
        else if (t[NMAX]<0.0) std+=EXTERR_EPH*SQR(t[NMAX])/2.0;
        *vare=SQR(std);
    }
    /* linear interpolation for clock */
    t[0]=timediff(time,nav->peph[index  ].time);
    t[1]=timediff(time,nav->peph[index+1].time);
    c[0]=nav->peph[index  ].pos[sat-1][3];
    c[1]=nav->peph[index+1].pos[sat-1][3];

    if (t[0]<=0.0) {
        if ((dts[0]=c[0])!=0.0) {
            std=nav->peph[index].std[sat-1][3]*CLIGHT-EXTERR_CLK*t[0];
        }
    }
    else if (t[1]>=0.0) {
        if ((dts[0]=c[1])!=0.0) {
            std=nav->peph[index+1].std[sat-1][3]*CLIGHT+EXTERR_CLK*t[1];
        }
    }
    else if (c[0]!=0.0&&c[1]!=0.0) {
        dts[0]=(c[1]*t[0]-c[0]*t[1])/(t[0]-t[1]);
        i=t[0]<-t[1]?0:1;
        std = nav->peph[index+i].std[sat-1][3] * CLIGHT + EXTERR_CLK * fabs(t[i]);
    }
    else {
        dts[0]=0.0;
    }
    if (varc) *varc=SQR(std);
    return 1;
}

/* satellite clock by precise clock ------------------------------------------*/
static int pephclk1(gtime_t time, int sat, const nav_t *nav, double *dts,
                    double *varc)
{
    double t[2],c[2],std;
    int i,j,k,index;

    char tstr[40];
    trace(4,"pephclk : time=%s sat=%2d\n",time2str(time,tstr,3),sat);

    if (nav->nc<2||
        timediff(time,nav->pclk[0].time)<-MAXDTE||
        timediff(time,nav->pclk[nav->nc-1].time)>MAXDTE) {
        trace(3,"no prec clock %s sat=%2d\n",time2str(time,tstr,0),sat);
        return 0;
    }
    /* binary search */
    for (i=0,j=nav->nc-1;i<j;) {
        k=(i+j)/2;
        if (timediff(nav->pclk[k].time,time)<0.0) i=k+1; else j=k;
    }
    index=i<=0?0:i-1;

    /* linear interpolation for clock */
    t[0]=timediff(time,nav->pclk[index  ].time);
    t[1]=timediff(time,nav->pclk[index+1].time);
    c[0]=nav->pclk[index  ].clk[sat-1][0];
    c[1]=nav->pclk[index+1].clk[sat-1][0];

    if (t[0]<=0.0) {
        if ((dts[0]=c[0])==0.0) return 0;
        std=nav->pclk[index].std[sat-1][0]*CLIGHT-EXTERR_CLK*t[0];
    }
    else if (t[1]>=0.0) {
        if ((dts[0]=c[1])==0.0) return 0;
        std=nav->pclk[index+1].std[sat-1][0]*CLIGHT+EXTERR_CLK*t[1];
    }
    else if (c[0]!=0.0&&c[1]!=0.0) {
        dts[0]=(c[1]*t[0]-c[0]*t[1])/(t[0]-t[1]);
        i=t[0]<-t[1]?0:1;
        std=nav->pclk[index+i].std[sat-1][0]*CLIGHT+EXTERR_CLK*fabs(t[i]);
    }
    else {
        trace(3,"prec clock outage %s sat=%2d\n",time2str(time,tstr,0),sat);
        return 0;
    }
    if (varc) *varc=SQR(std);
    return 1;
}
// Precise clock -------------------------------------------------------------
// Search for a precise clock in either the precise clock or the precise
// ephemeris data, in this order.
// Args   : gtime_t time       I   time (GPST)
//          int    sat         I   satellite number
//          nav_t  *nav        I   navigation data
//          double *dts        O   satellite clock bias (s)
//          double *var        O   satellite clock variance (m^2)
// Return : 1 in success; 0 on failure.
//
// Note: the dts and varc outputs are not modified on failure.
extern int pephclk(gtime_t time, int sat, const nav_t *nav, double *dts, double *varc) {

  if (pephclk1(time, sat, nav, dts, varc)) return 1;
  double rs[3], dts2;
  if (!pephpos(time, sat, nav, rs, &dts2, NULL, varc)) return 0;
  if (dts2 == 0.0) return 0;
  *dts = dts2;
  return 1;
}

/* satellite antenna phase center offset ---------------------------------------
* compute satellite antenna phase center offset in ecef
* args   : gtime_t time       I   time (gpst)
*          double *rs         I   satellite position and velocity (ecef)
*                                 {x,y,z,vx,vy,vz} (m|m/s)
*          int    sat         I   satellite number
*          nav_t  *nav        I   navigation data
*          double *dant       O   satellite antenna phase center offset (ecef)
*                                 {dx,dy,dz} (m) (iono-free LC value)
* return : none
* notes  : iono-free LC frequencies defined as follows:
*            GPS/QZSS : L1-L2
*            GLONASS  : G1-G2
*            Galileo  : E1-E5b
*            BDS      : B1I-B3I
*            NavIC    : L5-S
*-----------------------------------------------------------------------------*/
/* satellite body-fixed coordinate axes in ECEF ----------------------------*/
static int sat_body_axes(gtime_t time, const double *rs, int sat,
                         const nav_t *nav, double *ex, double *ey, double *ez)
{
    double es[3],r[3],rsun[3],gmst,erpv[5]={0};
    int i;

    if (nav&&nav->nobx>0&&satquat(time,sat,nav,ex,ey,ez)) {
        return 1;
    }
    sunmoonpos(gpst2utc(time),erpv,rsun,NULL,&gmst);
    for (i=0;i<3;i++) r[i]=-rs[i];
    if (!normv3(r,ez)) return 0;
    for (i=0;i<3;i++) r[i]=rsun[i]-rs[i];
    if (!normv3(r,es)) return 0;
    cross3(ez,es,r);
    if (!normv3(r,ey)) return 0;
    cross3(ey,ez,ex);
    return 1;
}
/* per-frequency satellite antenna phase center offset in ECEF ---------------
* args   : gtime_t time       I   time (gpst)
*          double *rs         I   satellite position (ecef) (m)
*          int    sat         I   satellite number
*          int    frq         I   frequency index (0..NFREQ-1)
*          nav_t  *nav        I   navigation data
*          double *dant       O   satellite antenna PCO vector in ECEF (m)
* return : status (1:ok, 0:error/unavailable)
*-----------------------------------------------------------------------------*/
extern int satantpco(gtime_t time, const double *rs, int sat, int frq,
                     const nav_t *nav, double *dant)
{
    const pcv_t *pcv;
    double ex[3],ey[3],ez[3];
    int i;

    dant[0]=dant[1]=dant[2]=0.0;
    if (!nav||sat<=0||sat>MAXSAT||frq<0||frq>=NFREQ) return 0;
    pcv=nav->pcvs+sat-1;
    if (pcv->off[frq][0]==0.0&&pcv->off[frq][1]==0.0&&pcv->off[frq][2]==0.0) {
        return 0;
    }
    if (!sat_body_axes(time,rs,sat,nav,ex,ey,ez)) return 0;
    for (i=0;i<3;i++) {
        dant[i]=pcv->off[frq][0]*ex[i]+pcv->off[frq][1]*ey[i]+pcv->off[frq][2]*ez[i];
    }
    return 1;
}
/* satellite antenna phase center offset ---------------------------------------
* compute satellite antenna phase center offset in ecef
* args   : gtime_t time       I   time (gpst)
*          double *rs         I   satellite position and velocity (ecef) (m|m/s)
*          int    sat         I   satellite number
*          nav_t  *nav        I   navigation data
*          double *dant       O   satellite antenna phase center offset (ecef) (m)
* return : none
* notes  : iono-free LC of L1/L2 (GPS/QZS), G1/G2 (GLO), E1/E5b (GAL),
*          B1I/B3I (BDS), L5/S (IRNSS)
*-----------------------------------------------------------------------------*/
extern void satantoff(gtime_t time, const double *rs, int sat, const nav_t *nav,
                      double *dant)
{
    const pcv_t *pcv=nav->pcvs+sat-1;
    double ex[3],ey[3],ez[3],freq[2];
    double C1,C2,dant1,dant2;
    int i,sys;

    char tstr[40];
    trace(4,"satantoff: time=%s sat=%2d\n",time2str(time,tstr,3),sat);

    dant[0]=dant[1]=dant[2]=0.0;

    if (!sat_body_axes(time,rs,sat,nav,ex,ey,ez)) return;

    /* iono-free LC coefficients */
    sys=satsys(sat,NULL);
    if (sys==SYS_GPS||sys==SYS_QZS) { /* L1-L2 */
        freq[0]=FREQL1;
        freq[1]=FREQL2;
    }
    else if (sys==SYS_GLO) { /* G1-G2 */
        freq[0]=sat2freq(sat,CODE_L1C,nav);
        freq[1]=sat2freq(sat,CODE_L2C,nav);
    }
    else if (sys==SYS_GAL) { /* E1-E5b */
        freq[0]=FREQL1;
        freq[1]=FREQE5b;
    }
    else if (sys==SYS_CMP) { /* B1I-B3I */
        freq[0]=FREQ1_CMP;
        freq[1]=FREQ3_CMP;
    }
    else if (sys==SYS_IRN) { /* L5-S */
        freq[0]=FREQL5;
        freq[1]=FREQs;
    }
    else return;

    C1= SQR(freq[0])/(SQR(freq[0])-SQR(freq[1]));
    C2=-SQR(freq[1])/(SQR(freq[0])-SQR(freq[1]));

    /* iono-free LC */
    for (i=0;i<3;i++) {
        dant1=pcv->off[0][0]*ex[i]+pcv->off[0][1]*ey[i]+pcv->off[0][2]*ez[i];
        dant2=pcv->off[1][0]*ex[i]+pcv->off[1][1]*ey[i]+pcv->off[1][2]*ez[i];
        dant[i]=C1*dant1+C2*dant2;
    }
}
/* satellite position/clock by precise ephemeris/clock -------------------------
* compute satellite position/clock with precise ephemeris/clock
* args   : gtime_t time       I   time (gpst)
*          int    sat         I   satellite number
*          nav_t  *nav        I   navigation data
*          int    opt         I   sat position option
*                                 (0: center of mass, 1: antenna phase center)
*          double *rs         O   sat position and velocity (ecef)
*                                 {x,y,z,vx,vy,vz} (m|m/s)
*          double *dts        O   sat clock {bias,drift} (s|s/s)
*          double *var        IO  sat position and clock error variance (m)
*                                 (NULL: no output)
* return : status (1:ok,0:error or data outage)
* notes  : clock includes relativistic correction but does not contain code bias
*          before calling the function, nav->peph, nav->ne, nav->pclk and
*          nav->nc must be set by calling readsp3(), readrnx() or readrnxt()
*          if precise clocks are not set, clocks in sp3 are used instead
*-----------------------------------------------------------------------------*/
extern int peph2pos(gtime_t time, int sat, const nav_t *nav, int opt,
                    double *rs, double *dts, double *var)
{
    gtime_t time_tt;
    double rss[3],rst[3],dtss[1],dtst[1],dant[3]={0},vare=0.0,varc=0.0,tt=1E-3;
    int i;

    char tstr[40];
    trace(4,"peph2pos: time=%s sat=%2d opt=%d\n",time2str(time,tstr,3),sat,opt);

    if (sat<=0||MAXSAT<sat) return 0;

    /* satellite position and clock bias */
    if (!pephpos(time,sat,nav,rss,dtss,&vare,&varc)) return 0;
    pephclk1(time, sat, nav, dtss, &varc);

    time_tt=timeadd(time,tt);
    if (!pephpos(time_tt,sat,nav,rst,dtst,NULL,NULL)) return 0;
    pephclk1(time_tt, sat, nav, dtst, NULL);

    /* satellite antenna offset correction */
    if (opt) {
        satantoff(time,rss,sat,nav,dant);
    }
    for (i=0;i<3;i++) {
        rs[i  ]=rss[i]+dant[i];
        rs[i+3]=(rst[i]-rss[i])/tt;
    }
    /* relativistic effect correction */
    if (dtss[0]!=0.0) {
        dts[0]=dtss[0]-2.0*dot3(rs,rs+3)/CLIGHT/CLIGHT;
        dts[1]=(dtst[0]-dtss[0])/tt;
    }
    else { /* no precise clock */
        dts[0]=dts[1]=0.0;
    }
    if (var) *var=vare+varc;

    return 1;
}
