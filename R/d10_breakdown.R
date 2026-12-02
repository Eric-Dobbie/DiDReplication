# =============================================================================
# d10_breakdown.R  --  Breakdown value (sensitivity analysis) for the one
# significant estimate: full-panel stacked ATT on the dropper sample,
# -0.119 (SE 0.047). §5 Advice 4 (Rambachan & Roth 2023 via HonestDiD).
#
# NEW analysis. Does NOT modify existing scripts/outputs. Requires the RAW DATA
# (data/dta.csv) and the packages lfe + HonestDiD (did optional). If a package
# is missing the script stops with a clear message -- it does NOT reimplement.
#
# Liu (2025, arXiv:2509.01829) "CohortHonestDiD": no public code located as of
# this writing (see RESULTS), so Step 3 is skipped and Rambachan-Roth (Step 2)
# is the PRIMARY analysis. If the package becomes available, add it here.
#
# Spec matched to R/d6_verify.R: droppers (6 reversal agencies removed);
# model felm(any.fatalities ~ . | agency_stack + year.cohort | 0 | agency.id);
# the 741 non-changers attached only to stacks with g >= 2004 (g - WINDOW >=
# FIRST_OUT); clustering by agency.id.
#
# Outputs: output/d10_eventstudy_coefs.csv, output/d10_support.csv,
#          output/d10_breakdown.csv, figures/honestdid_sd.pdf, _rm.pdf
# =============================================================================
DATA<-Sys.getenv("DIDREP_DATA",unset="data"); OUT<-Sys.getenv("DIDREP_OUT",unset="output")
FIG<-Sys.getenv("DIDREP_FIG",unset="figures")
FIRST_OUT<-2000; LAST<-2020; WINDOW<-4            # WINDOW is the P&P control-attachment lag (g>=2004)

# ---- hard dependency checks (stop, do not reimplement) ----------------------
need<-c("lfe","HonestDiD"); miss<-need[!sapply(need,requireNamespace,quietly=TRUE)]
if(length(miss)) stop(sprintf("Missing package(s): %s. Install (HonestDiD via remotes::install_github('asheshrambachan/HonestDiD')) and re-run. Not reimplemented.",paste(miss,collapse=", ")))
if(!file.exists(file.path(DATA,"dta.csv"))) stop(sprintf("Raw data %s/dta.csv not found; this analysis needs it.",DATA))
suppressMessages({library(lfe); library(HonestDiD); library(ggplot2)})

# ---- data + stack construction (verbatim from R/d6_verify.R:13-38) ----------
REV<-c("revere massachusetts","portsmouth new hampshire","memphis tennessee","fall river massachusetts","ramapo new york","springfield massachusetts")
code<-function(d){ d$agency.num<-as.numeric(factor(d$agency.id))
  d$yc<-ave(d$year.changed,d$agency.id,FUN=function(x){v<-x[!is.na(x)];if(length(v))min(v) else NA_real_})
  d$gname<-ifelse(is.na(d$yc)&d$no.req==0,0,ifelse(is.na(d$yc)&d$no.req==1,1987,d$yc)); d }
dta<-code(read.csv(file.path(DATA,"dta.csv")))
build_stack<-function(d){ coh<-sort(unique(d$year.changed[!is.na(d$year.changed)&d$year.changed>=FIRST_OUT]))
  nc<-d[d$change.type=="No Change",]; parts<-list()
  for(g in coh){ tr<-d[!is.na(d$year.changed)&d$year.changed==g,]; tr$cohort<-g; tr$treat<-1L; parts[[length(parts)+1L]]<-tr
    if(g-WINDOW>=FIRST_OUT){ ct<-nc; ct$cohort<-g; ct$treat<-0L; parts[[length(parts)+1L]]<-ct } }
  r<-do.call(rbind,parts); r$year.cohort<-as.numeric(paste0(r$year,r$cohort)); r$agency_stack<-paste(r$agency.id,r$cohort,sep="__"); r }

# =============================================================================
# STEP 1 helpers: pooled estimate + stacked event study with binned endpoints
# =============================================================================
pooled<-function(samp){                              # reproduce the pooled ATT/SE
  m<-felm(any.fatalities~no.req|agency_stack+year.cohort|0|agency.id,data=samp[!is.na(samp$any.fatalities),])
  c(att=unname(coef(m)["no.req"]), se=unname(sqrt(diag(vcov(m)))["no.req"])) }

# Relative-time event study. e = year - cohort. Reference e = -1 omitted.
# Window [-W,+W]; ENDPOINTS BINNED (e <= -W into -W, e >= +W into +W) so no
# observations are dropped. Treated-only indicators (controls stay treat==0).
eventstudy<-function(samp,W){
  est<-samp[!is.na(samp$any.fatalities),]; est$e<-est$year-est$cohort
  ks<-setdiff(-W:W,-1L); nm<-paste0("D",ifelse(ks<0,"m",""),abs(ks))
  for(i in seq_along(ks)){ k<-ks[i]
    ind<-if(k==-W) (est$e<=-W) else if(k==W) (est$e>=W) else (est$e==k)
    est[[nm[i]]]<-as.integer(est$treat==1L & ind) }
  f<-as.formula(paste0("any.fatalities~",paste(nm,collapse="+"),"|agency_stack+year.cohort|0|agency.id"))
  m<-felm(f,data=est)
  b<-coef(m)[nm]; V<-vcov(m)[nm,nm]                  # ordered pre(-W..-2) then post(0..W)
  list(ks=ks,nm=nm,beta=as.numeric(b),se=sqrt(diag(V)),V=as.matrix(V),
       numPre=sum(ks<0),numPost=sum(ks>=0),est=est,W=W) }

support<-function(es){                               # per-e contributing cohorts + treated share
  d<-es$est[es$est$treat==1L,]; rows<-list()
  for(i in seq_along(es$ks)){ k<-es$ks[i]
    sel<-if(k==-es$W) (d$e<=-es$W) else if(k==es$W) (d$e>=es$W) else (d$e==k)
    sub<-d[sel,]; if(!nrow(sub)) next; tot<-nrow(sub)
    for(g in sort(unique(sub$cohort))){ sg<-sub[sub$cohort==g,]
      rows[[length(rows)+1L]]<-data.frame(window=2*es$W+1,e=k,cohort=g,
        n_treated=length(unique(sg$agency.id)),n_obs=nrow(sg),share=nrow(sg)/tot) } }
  do.call(rbind,rows) }

# =============================================================================
# STEP 2 helpers: HonestDiD (Delta^SD primary, Delta^RM secondary)
# =============================================================================
# breakdown = smallest grid value whose 95% robust CI includes 0 (for a point
# estimate < 0, that means upper bound >= 0).
breakdown_of<-function(res, key){ r<-res[order(res[[key]]),]; hit<-r[r$ub>=0,]
  if(nrow(hit)) hit[[key]][1] else NA_real_ }

run_honest<-function(es, target, sample_lab){
  np<-es$numPost
  l_vec<-if(target=="avg") rep(1/np,np) else HonestDiD::basisVector(index=1,size=np)  # e=0 is first post
  orig<-HonestDiD::constructOriginalCS(betahat=es$beta,sigma=es$V,numPrePeriods=es$numPre,
          numPostPeriods=np,l_vec=l_vec,alpha=0.05)
  # ---- Delta^SD (smoothness): grid, then refine near the crossing ----------
  Mg<-seq(0,0.05,by=0.001)
  sd<-HonestDiD::createSensitivityResults(betahat=es$beta,sigma=es$V,numPrePeriods=es$numPre,
        numPostPeriods=np,method="C-LF",Mvec=Mg,l_vec=l_vec,alpha=0.05)
  bM<-breakdown_of(sd,"M")
  if(!is.na(bM)){ fine<-seq(max(0,bM-0.001),bM+0.001,by=0.0001)
    sdf<-HonestDiD::createSensitivityResults(betahat=es$beta,sigma=es$V,numPrePeriods=es$numPre,
          numPostPeriods=np,method="C-LF",Mvec=fine,l_vec=l_vec,alpha=0.05)
    bM<-breakdown_of(sdf,"M") }
  ci0<-sd[sd$M==0,]                                   # robust CI at M=0 (linear pre-trend extrapolation)
  # ---- Delta^RM (relative magnitudes): Mbar grid 0..2 ----------------------
  Mb<-seq(0,2,by=0.05)
  rm<-HonestDiD::createSensitivityResults_relativeMagnitudes(betahat=es$beta,sigma=es$V,
        numPrePeriods=es$numPre,numPostPeriods=np,method="C-LF",Mbarvec=Mb,l_vec=l_vec,alpha=0.05)
  bMbar<-breakdown_of(rm,"Mbar")
  rows<-rbind(
    data.frame(sample=sample_lab,window=2*es$W+1,target=target,restriction="SD",
               original_lb=orig$lb,original_ub=orig$ub,robust0_lb=ci0$lb[1],robust0_ub=ci0$ub[1],
               breakdown=bM,units="M = kink in trend per period (outcome units/period)"),
    data.frame(sample=sample_lab,window=2*es$W+1,target=target,restriction="RM",
               original_lb=orig$lb,original_ub=orig$ub,robust0_lb=NA,robust0_ub=NA,
               breakdown=bMbar,units="Mbar = max post-period violation / max pre-period violation"))
  list(rows=rows, sd=sd, rm=rm, orig=orig) }

# =============================================================================
# DRIVER
# =============================================================================
samples<-list(droppers=code(dta[!(dta$agency.id %in% REV),]))
if(identical(Sys.getenv("DIDREP_D10_DECK"),"1")) samples$deck<-code(dta)   # Step 4 (optional)

coefs<-list(); supp<-list(); brk<-list(); figstore<-list()
for(sl in names(samples)){ st<-build_stack(samples[[sl]])
  p<-pooled(st); cat(sprintf("[%s] pooled ATT=%.4f SE=%.4f\n",sl,p["att"],p["se"]))
  if(sl=="droppers" && (abs(p["att"]+0.119)>5e-4 || abs(p["se"]-0.047)>1.5e-3))
    stop(sprintf("Pooled droppers estimate %.4f (%.4f) does not match -0.119 (0.047); stopping.",p["att"],p["se"]))
  for(W in c(5,4)){ es<-eventstudy(st,W)
    coefs[[length(coefs)+1L]]<-data.frame(sample=sl,window=2*W+1,e=es$ks,coef=es$beta,se=es$se)
    supp[[length(supp)+1L]]<-cbind(sample=sl,support(es))
    write.csv(round(es$V,8),file.path(OUT,sprintf("d10_vcov_%s_w%d.csv",sl,2*W+1)))  # full clustered vcov
    for(tg in c("avg","e0")){ h<-run_honest(es,tg,sl); brk[[length(brk)+1L]]<-h$rows
      if(sl=="droppers" && W==5) figstore[[tg]]<-h } } }

write.csv(do.call(rbind,coefs),file.path(OUT,"d10_eventstudy_coefs.csv"),row.names=FALSE)
write.csv(do.call(rbind,supp), file.path(OUT,"d10_support.csv"),row.names=FALSE)
write.csv(do.call(rbind,brk),  file.path(OUT,"d10_breakdown.csv"),row.names=FALSE)

# ---- figures (primary: droppers, window [-5,5], target = avg post) ----------
h<-figstore[["avg"]]
gsd<-HonestDiD::createSensitivityPlot(h$sd[h$sd$M<=0.05,],h$orig)+
  labs(title="Smoothness (Delta^SD): robust 95% CI for mean post-ATT vs M",x="M",y="ATT")
ggsave(file.path(FIG,"honestdid_sd.pdf"),gsd,width=6.5,height=4.5,device=cairo_pdf)
grm<-HonestDiD::createSensitivityPlot_relativeMagnitudes(h$rm,h$orig)+
  labs(title="Relative magnitudes (Delta^RM): robust 95% CI for mean post-ATT vs Mbar",x="Mbar",y="ATT")
ggsave(file.path(FIG,"honestdid_rm.pdf"),grm,width=6.5,height=4.5,device=cairo_pdf)

cat("\nWrote d10_eventstudy_coefs.csv, d10_support.csv, d10_breakdown.csv, d10_vcov_*.csv,\n")
cat("  figures/honestdid_sd.pdf, honestdid_rm.pdf\n")
print(do.call(rbind,brk),row.names=FALSE)
