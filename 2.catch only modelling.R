#---1. DEFINE GLOBALS----- 
library(tidyverse)
library(data.table)
library(Hmisc)
library(tictoc)
library(foreach)
library(doSNOW)
library(datalowSA)
library(gridExtra)
library(JABBA)
library(TruncatedDistributions)
library(r4ss)
library(zoo)
library(scales)
library(ggpubr)
library(doParallel)
library(rlist)
library(MASS)
library(patchwork)
library(cowplot)
library(ggrepel)

Usr="myb"
handl_OneDrive=function(x)paste('C:/Users',Usr,'OneDrive - Department of Primary Industries and Regional Development/Matias',x,sep='/')
source.hnld=handl_OneDrive("Analyses/SOURCE_SCRIPTS/Git_Population.dynamics/")
fn.source=function(script)source(paste(source.hnld,script,sep=""))
fn.source1=function(script)source(paste(handl_OneDrive("Analyses/Population dynamics/Git_Stock.assessments/"),script,sep=""))
fn.source1("auxiliary_functions.r")
fn.source1("SS3_functions.R")
fn.in=function(NM) fread(paste(Dat.repository,NM,sep=""),data.table=FALSE)
source(handl_OneDrive('Analyses/SOURCE_SCRIPTS/Git_other/ggplot.themes.R'))
source(handl_OneDrive("Analyses/SOURCE_SCRIPTS/Git_other/send.emails.R"))
Send.email.to="matias.braccini@dpird.wa.gov.au"

Dat.repository=handl_OneDrive('Analyses/Data_outs/')  #locations where all data are stored  

catch.only=c('DBSRA','CMSY','SSS')
KTCH.UNITS="TONNES" #"KGS"    
if(KTCH.UNITS=="KGS") unitS=1000
if(KTCH.UNITS=="TONNES") unitS=1
Keep.species=c("grey nurse shark","white shark")   #define shark ETPs to assess  
names(Keep.species)=c(8001,10003)
N.sp=length(Keep.species)
TDGLDF.disc.assumed.PCM="BaseCase" #"100%"  Assumed PCM for reconstructed discards in TDGLDF
prop.disc.ER=.4 #Proportion of vessels discarding eagle rays in last 5 years (extracted from catch and effort returns)
All.species.names=read.csv(handl_OneDrive("Data/Species_names_shark.only.csv"))%>%
                  mutate(Name=tolower(Name))%>%
                  filter(!(SPECIES==18014 & Name=="australian blacktip shark"))%>%
                  rename(SNAME=Name)%>%
                  arrange(SPECIES)
prelim=FALSE

#modelling arguments
do.r.prior=do.steepness=FALSE
First.Age=1
Max.Age.up.Scaler=1.3
Nsim.dem=5e3
k.Linf.cor=-0.99
Max.r.value=0.55
Min.r.value=0.025
reset.max.Age=FALSE          #set max Age to mean of max.age and max age.max
fill.NA.Max.Age.Max=TRUE     #fill in NA max.Age.max with Max.Age.up.Scaler 
RESAMP="YES"
linear.fec="NO"

future.models=NULL # 'Catch_only' if want to use future projections with average catch
external.wd=TRUE 
hndl='Analyses/ETPs/Outputs'
nsims=2e4    #1e4
nsims.SS=500  #500
modify.r_k_bounds.for.convergence=TRUE
CMSY.method="Haddon"
Tar.prop.bmsny=1.2
Biomass.threshold="Bmsy"
Minimum.acceptable.blim=0.2
Lim.prop.bmsy=0.5
do.parallel.SSS=FALSE #TRUE
SSS_criteria.delta.fin.dep=0.02
do.random.h=TRUE  #take a random sample of h and M for SS or use empirical distributions
Max.h.shark=.8   #mean of blue shark h (ICCAT 2023 assessment; Cortes 2016, Kai & Fujinami 2018).
Min.h.shark=.3  #He et al 2006, Jason Cope suggestion
TL.bins.cm=5  # size bin
SS.first.mature_1=FALSE 
Plus.gp.size=1.25                         #add 25% to max size make sure no accumulation of survivals in last size class
bump.up.max.size.population=FALSE         #leave as FALSE so SS flags when Linf is too high
resample.h.greynurse=FALSE  #no need to resample h
drop.min.pop.bin.size=NULL  #reduce min pop size bin a bit
do.ensemble.simulations=FALSE
Ensemble.weight='equal'
Wei.SSS=2               #give more weight to SSS given biological realism
n.last.catch.yrs_MSY.catch.only=5
col.Target='forestgreen'
col.Threshold='orange'
col.Limit='red'
COM.limit=1  #as proportion of MSY
COM.threshold=0.8
COM.target=0.5
do.F.series=do.F.over.Fmsy.series=FALSE
do.B.over.Bmsy.series=TRUE

#---2. Catch --------------------------------------
Get.ktch=fn.import.catch.data(KTCH.UNITS) 
Indo.IUU.apprehensions.only=read.csv(paste0(Dat.repository,'recons_Indo.IUU_based only on apprehensions.csv'))
if(KTCH.UNITS=="TONNES") Indo.IUU.apprehensions.only$LIVEWT.c=Indo.IUU.apprehensions.only$LIVEWT.c/1000
dumi.INDO=Get.ktch$Total%>%
              filter(Data.set=='Indonesia')%>%
              dplyr::select(-LIVEWT.c)%>%
              left_join(Indo.IUU.apprehensions.only%>%dplyr::select(FINYEAR,SPECIES,LIVEWT.c),
                        by=c('FINYEAR','SPECIES'))
Tot.Ktch=Get.ktch$Total%>% #using forfeitures drives greynurse catch in recent years too high, use apprehensions only
          filter(!Data.set=='Indonesia')%>%
          bind_rows(dumi.INDO)
ktch.combined=Tot.Ktch%>%
                group_by(SPECIES,Name,finyear)%>%
                summarise(Tonnes=sum(LIVEWT.c,na.rm=T), .groups = 'drop')%>%
                filter(SPECIES%in%as.numeric(names(Keep.species)))%>%
                filter(!SPECIES==10003)  #white shark catch recons incomplete, use White shark demography instead

White.shark.recons.ktch=read.csv(file.path(handl_OneDrive('Analyses/Demography/White shark/Outputs'),
                                           'Reconstructed.catches_liveweight.csv'))%>%
  mutate(SPECIES=10003,
         Name='white shark',
         finyear=year,
         Tonnes=median/1000)%>%
        dplyr::select(colnames(ktch.combined))%>%
        filter(finyear%in%unique(ktch.combined$finyear))
Mx.Yr=max(White.shark.recons.ktch$finyear)
add.missin.yrs=ktch.combined$finyear[which(ktch.combined$finyear>Mx.Yr)]
if(length(add.missin.yrs)>0)
{
  Effort.monthly=fn.in(NM='Annual.total.eff.days.csv')
  Prop.Eff=Effort.monthly%>%
            mutate(finyear=as.numeric(substr(FINYEAR,1,4)))%>%
            filter(finyear%in%c(Mx.Yr,add.missin.yrs))%>%
            mutate(Prop=Total/Total[1])%>%
            filter(finyear%in%add.missin.yrs)%>%
            dplyr::select(finyear,Prop)
  dumi=White.shark.recons.ktch%>%
       filter(finyear==Mx.Yr)%>%
    uncount(length(add.missin.yrs))%>%
    mutate(finyear=add.missin.yrs)%>%
    left_join(Prop.Eff,by='finyear')%>%
    mutate(Tonnes=Tonnes*Prop)%>%
    dplyr::select(-Prop)
  White.shark.recons.ktch=rbind(White.shark.recons.ktch,dumi)
}
ktch.combined=rbind(ktch.combined,White.shark.recons.ktch)
if(prelim)
{
   ktch.combined%>%
     ggplot(aes(finyear,Tonnes,color=Name))+
     geom_point()
}
Last.yr.ktch=Tot.Ktch%>%
  filter(finyear==max(Tot.Ktch$finyear))%>%distinct(FINYEAR)%>%pull(FINYEAR)
Last.yr.ktch="2023-24"
Last.yr.ktch.numeric=as.numeric(substr(Last.yr.ktch,1,4)) 

#---3. Life history and demography --------------------------------------
LH.data=read.csv(handl_OneDrive('Data/Life history parameters/Life_History.csv'))

#Run demography (r and h)
if(do.r.prior)
{
  fn.source("Leslie.matrix.R") 
  store.species.r_M.age.invariant=vector('list',N.sp)
  names(store.species.r_M.age.invariant)=Keep.species
  store.species.M_M.age.invariant=store.species.G_M.age.invariant=store.species.r_M.age.invariant
  store.species.r_M.at.age=store.species.M_M.at.age=store.species.G_M.at.age=store.species.r_M.age.invariant
  set.seed(1234)
  store.species.r=vector('list',N.sp)
  names(store.species.r)=Keep.species
  tic()
  for(l in 1:N.sp)  #0.013 sec per iteration per species; no parallel processing implementation as it stuffs up Mmin and Mmean
  {
    print(paste('r calculation -------------',Keep.species[l]))  
    
    LH=LH.data%>%filter(SPECIES==names(Keep.species)[l])
    LH$k=LH$K
    #if no sd, replace with mean from those species with sd
    if(is.na(LH$FL_inf.sd)) LH$FL_inf.sd=0.038*LH$FL_inf  
    if(is.na(LH$k.sd)) LH$k.sd=0.088*LH$k  

    #Get r prior
    #Age invariant M
    what.M<<-'age.invariant'
    M.averaging<<-"min" #Not Applicable as only Dureiul's methods used. If using multiple methods with equal weight, 'min' yields rmax, Cortes pers com
    GET.all.Ms=TRUE
    Max_Age_max=LH$Max_Age_max
    if(is.na(Max_Age_max)) Max_Age_max=LH$Max_Age*Max.Age.up.Scaler
    Amx=c(LH$Max_Age,Max_Age_max)

    r.prior.dist_M.age.invariant=with(LH,fun.rprior.dist(Nsims=Nsim.dem,
                                                         K=k,
                                                         LINF=FL_inf*a_FL.to.TL+b_FL.to.TL,
                                                         K.sd=k.sd,
                                                         LINF.sd=FL_inf.sd*a_FL.to.TL+b_FL.to.TL,
                                                         k.Linf.cor=k.Linf.cor,
                                                         Amax=Amx,
                                                         MAT=c(Age_50_Mat_min,Age_50_Mat_max),
                                                         FecunditY=c(Fecu_min,Fecu_max),
                                                         Cycle=c(Cycle,Cycle_max),
                                                         BWT=b_w8t,
                                                         AWT=a_w8t,
                                                         LO=LF_o*a_FL.to.TL+b_FL.to.TL)) #size vars as TL
    #Mortality at age
    what.M<<-'at.age'
    M.averaging<<-"mean"
    GET.all.Ms=FALSE
    mean.donotwork=NULL
    if(!Keep.species[l]%in%mean.donotwork)  
    {
      r.prior.dist_M.at.age=with(LH,fun.rprior.dist(Nsims=Nsim.dem,
                                                    K=k,
                                                    LINF=FL_inf*a_FL.to.TL+b_FL.to.TL,
                                                    K.sd=k.sd,
                                                    LINF.sd=FL_inf.sd*a_FL.to.TL+b_FL.to.TL,
                                                    k.Linf.cor=k.Linf.cor,
                                                    Amax=Amx,
                                                    MAT=c(Age_50_Mat_min,Age_50_Mat_max),
                                                    FecunditY=c(Fecu_min,Fecu_max),
                                                    Cycle=c(Cycle,Cycle_max),
                                                    BWT=b_w8t,
                                                    AWT=a_w8t,
                                                    LO=LF_o*a_FL.to.TL+b_FL.to.TL)) #size vars as TL
    }
    if(Keep.species[l]%in%mean.donotwork) r.prior.dist_M.at.age=r.prior.dist_M.age.invariant
    
    store.species.r[[l]]=list(r.prior.dist_M.age.invariant=r.prior.dist_M.age.invariant,
                              r.prior.dist_M.at.age=r.prior.dist_M.at.age)
  }
  toc()    
  if("plyr"%in%.packages()) detach("package:plyr", unload=TRUE)
  
  #Extract quantities
  store.species.r_M.age.invariant=lapply(store.species.r, function(x) x[[1]])
  store.species.r_M.at.age=lapply(store.species.r, function(x) x[[2]])
  names(store.species.r_M.age.invariant)=names(store.species.r_M.at.age)=Keep.species
  for(l in 1:N.sp)  
  {
    print(paste("extract r prior ","--",Keep.species[l]))
    PATH=handl_OneDrive(file.path(hndl,capitalize(Keep.species[l]),'demography'))
    if(!file.exists(PATH)) dir.create(file.path(PATH))
    setwd(PATH)
    
    #export life history parameter distributions
    Nms=names(store.species.r_M.age.invariant[[l]]$Input.pars[[1]])
      #plot priors
    bind_rows(store.species.r_M.age.invariant[[l]]$Input.pars)%>%
      gather(Variable, Value)%>%
      mutate(Variable=case_when(Variable == 'Max.age'~ 'Maximum age',
                                Variable == 'Age.mat'~ 'Age at 50% maturity',
                                Variable == 'Meanfec'~ 'Fecundity',
                                Variable == 'Reprod_cycle'~ 'Reprod cycle length',
                                Variable == 'Linf'~ 'Growth - Linf',
                                Variable == 'k'~ 'Growth - k',
                                TRUE ~ Variable))%>%
      ggplot(aes(x=Value))+
      geom_histogram(fill='#00BA38',color='black')+
      facet_wrap(~Variable,scales='free')+
      ylab('Frequency')+
      scale_x_continuous(breaks= pretty_breaks())+
      theme_PA()
    ggsave('Life_history_priors.tiff',width = 8,height = 6, dpi = 300, compression = "lzw")

    
      #export r
    write.csv(with(store.species.r_M.age.invariant[[l]],data.frame(shape=shape,rate=rate,mean=mean,sd=sd)),'r.prior_M.age.invariant.csv',row.names = F)
    write.csv(with(store.species.r_M.at.age[[l]],data.frame(shape=shape,rate=rate,mean=mean,sd=sd)),'r.prior_M.at.age.csv',row.names = F)
    
    #export G
    out.G_M.age.invariant=with(store.species.r_M.age.invariant[[l]],data.frame(mean=mean(G),sd=sd(G)))
    write.csv(out.G_M.age.invariant,'G.prior_M.age.invariant.csv',row.names = F)
    store.species.G_M.age.invariant[[l]]=out.G_M.age.invariant
    
    out.G_M.at.age=with(store.species.r_M.at.age[[l]],data.frame(mean=mean(G),sd=sd(G)))
    write.csv(out.G_M.at.age,'G.prior_M.at.age.csv',row.names = F)
    store.species.G_M.at.age[[l]]=out.G_M.at.age
    
    #export M
    out.M=store.species.r_M.age.invariant[[l]]$M
    n.dim=max(unlist(lapply(out.M,length)))
    for(ss in 1:length(out.M))
    {
      a=out.M[[ss]]
      delta=n.dim-length(a)
      if(delta>0) out.M[[ss]]=c(a,rep(NA,delta))
      rm(a)
    }
    out.M=do.call(rbind,out.M)
    names(out.M)=0:(n.dim-1)
    store.species.M_M.age.invariant[[l]]=out.M
    write.csv(out.M,"M_M.age.invariant.csv",row.names=FALSE)
    
    out.M=store.species.r_M.at.age[[l]]$M
    n.dim=max(unlist(lapply(out.M,length)))
    for(ss in 1:length(out.M))
    {
      a=out.M[[ss]]
      delta=n.dim-length(a)
      if(delta>0) out.M[[ss]]=c(a,rep(NA,delta))
      rm(a)
    }
    out.M=do.call(rbind,out.M)
    names(out.M)=0:(n.dim-1)
    store.species.M_M.at.age[[l]]=out.M
    write.csv(out.M,"M_M.at.age.csv",row.names=FALSE)
  }
  
  #Plot each M estimator 
  for(l in 1:N.sp)
  {
    print(paste("plot M derived for each estimator","--",Keep.species[l]))
    store.species.r_M.age.invariant[[l]]$nat.mort.sim%>%
      ggplot(aes(x=Age, y=M.mean,color=Method))+
      geom_point()+
      geom_errorbar(aes(ymin=M.mean-M.sd, ymax=M.mean+M.sd))+
      facet_wrap(~Method,ncol=2)+
      theme_PA()+
      theme(legend.position="none",
            axis.text.x = element_text(size=7,angle = 90, hjust=1))+
      ylab('M (+/- SD)')+scale_y_continuous(limits = c(0, NA))
    ggsave("M_all.tiff",width = 8,height = 6, dpi = 300, compression = "lzw")
  }
  
  rm(store.species.r)
}
if(!do.r.prior)
{
  store.species.r_M.age.invariant=vector('list',N.sp)
  for(l in 1:N.sp) 
  {
    hndl.dummy=file.path(handl_OneDrive(hndl),capitalize(Keep.species[l]),"demography")
    store.species.r_M.age.invariant[[l]]=read.csv(paste(hndl.dummy,"/r.prior_M.age.invariant.csv",sep=''))
  }
}

if(do.steepness)
{
  fn.source("Steepness.R")
  store.species.steepness_M.at.age=vector('list',N.sp)
  names(store.species.steepness_M.at.age)=Keep.species
  store.species.alpha_M.age.invariant=store.species.alpha_M.at.age=store.species.steepness_M.age.invariant=store.species.steepness_M.at.age
  store.species.h=vector('list',N.sp)
  names(store.species.h)=Keep.species
  GET.all.Ms=FALSE
  tic()
  for(l in 1:N.sp) 
  {
    print(paste('Steepness calculation -------------',Keep.species[l]))  
    
    LH=LH.data%>%filter(SPECIES==names(Keep.species)[l])
    LH$k=LH$K
    #if no sd, replace with mean from those species with sd
    if(is.na(LH$FL_inf.sd)) LH$FL_inf.sd=0.038*LH$FL_inf  
    if(is.na(LH$k.sd)) LH$k.sd=0.088*LH$k
    Max_Age_max=LH$Max_Age_max
    if(is.na(Max_Age_max)) Max_Age_max=LH$Max_Age*Max.Age.up.Scaler
    Amx=c(LH$Max_Age,Max_Age_max)
    
    SEL=rep(0,Max_Age_max)  #Fishing mortality set at 0 so selectivity has no effect
    
    
    #1. M at age
    M.averaging<<-"mean"   #Not Applicable as only Dureiul's methods used (previously, 'min' of multiple methods yielded too high h values for all species). 
    what.M<<-'at.age'
    steepNs_M.at.age=with(LH,fun.steepness(Nsims=Nsim.dem,
                                           K=k,
                                           LINF=FL_inf*a_FL.to.TL+b_FL.to.TL,
                                           Linf.sd=FL_inf.sd*a_FL.to.TL+b_FL.to.TL,
                                           k.sd=k.sd,
                                           first.age=First.Age,
                                           sel.age=SEL,
                                           F.mult=0,
                                           Amax=Amx,
                                           MAT=c(Age_50_Mat_min,Age_50_Mat_max),
                                           FecunditY=c(Fecu_min,Fecu_max),
                                           Cycle=c(Cycle,Cycle_max),
                                           sexratio=0.5,
                                           spawn.time = 0,
                                           AWT=a_w8t,
                                           BWT=b_w8t,
                                           LO=LF_o*a_FL.to.TL+b_FL.to.TL,
                                           Resamp=RESAMP,
                                           simsout=Nsim.dem/10))
    #2. Age invariant M
    #M.averaging<<-"min"
    what.M<<-'age.invariant'
    steepNs_M.age.invariant=with(LH,fun.steepness(Nsims=Nsim.dem,
                                                  K=k,
                                                  LINF=FL_inf*a_FL.to.TL+b_FL.to.TL,
                                                  Linf.sd=FL_inf.sd*a_FL.to.TL+b_FL.to.TL,
                                                  k.sd=k.sd,
                                                  first.age=First.Age,
                                                  sel.age=SEL,
                                                  F.mult=0,
                                                  Amax=Amx,
                                                  MAT=c(Age_50_Mat_min,Age_50_Mat_max),
                                                  FecunditY=c(Fecu_min,Fecu_max),
                                                  Cycle=c(Cycle,Cycle_max),
                                                  sexratio=0.5,
                                                  spawn.time = 0,
                                                  AWT=a_w8t,
                                                  BWT=b_w8t,
                                                  LO=LF_o*a_FL.to.TL+b_FL.to.TL,
                                                  Resamp=RESAMP,
                                                  simsout=Nsim.dem/10))
    rm(M.averaging)
    store.species.h[[l]]=list(steepNs_M.at.age=steepNs_M.at.age,steepNs_M.age.invariant=steepNs_M.age.invariant)
  }
  toc() 
  
  #Extract quantities
  steepNs_M.at.age=lapply(store.species.h, function(x) x[[1]])
  steepNs_M.age.invariant=lapply(store.species.h, function(x) x[[2]])
  names(steepNs_M.at.age)=names(steepNs_M.age.invariant)=Keep.species
  for(l in 1:N.sp)
  {
    print(paste("extract steepness value ","--",Keep.species[l]))
    PATH=handl_OneDrive(file.path(hndl,capitalize(Keep.species[l]),'steepness'))
    if(!file.exists(PATH)) dir.create(file.path(PATH))
    setwd(PATH)

    #export h, alpha and M
    steepNs=steepNs_M.at.age[[l]]
    out.h=with(steepNs,data.frame(mean=mean,sd=sd))
    write.csv(out.h,'h.prior_M.at.age.csv',row.names = F) 
    store.species.steepness_M.at.age[[l]]=out.h
    write.csv(steepNs$Alpha,'Alpha_M.at.age.csv',row.names = F) 
    store.species.alpha_M.at.age[[l]]=steepNs$Alpha
    out.M=steepNs$M
    n.dim=max(unlist(lapply(out.M,length)))
    for(ss in 1:length(out.M))
    {
      a=out.M[[ss]]
      delta=n.dim-length(a)
      if(delta>0) out.M[[ss]]=c(a,rep(NA,delta))
      rm(a)
    }
    out.M=do.call(rbind,out.M)
    names(out.M)=0:(n.dim-1)
    write.csv(out.M,"M_M.at.age.csv",row.names=FALSE)
    write.csv(steepNs$Runs,"Life.history_M.at.age.csv",row.names=FALSE)
    
    steepNs=steepNs_M.age.invariant[[l]]
    out.h=with(steepNs,data.frame(mean=mean,sd=sd))
    write.csv(out.h,'h.prior_M.age.invariant.csv',row.names = F) 
    store.species.steepness_M.age.invariant[[l]]=out.h
    write.csv(steepNs$Alpha,'Alpha_M.age.invariant.csv',row.names = F) 
    store.species.alpha_M.age.invariant[[l]]=steepNs$Alpha
    out.M=steepNs$M
    n.dim=max(unlist(lapply(out.M,length)))
    for(ss in 1:length(out.M))
    {
      a=out.M[[ss]]
      delta=n.dim-length(a)
      if(delta>0) out.M[[ss]]=c(a,rep(NA,delta))
      rm(a)
    }
    out.M=do.call(rbind,out.M)
    names(out.M)=0:(n.dim-1)
    write.csv(out.M,"M_M.age.invariant.csv",row.names=FALSE)
    write.csv(steepNs$Runs,"Life.history_M.age.invariant.csv",row.names=FALSE)
    rm(steepNs,out.M)
  }
  
  rm(store.species.h)
}
  
List_white.shark=list(r=c(0.0591,0.0413), r.sd=c(0.0391,0.0301),
                      h=c(0.5477, 0.4311), h.sd=c(0.1654, 0.1403))
List_greynurse.shark=list(r=c(0.0665,0.0427), r.sd=c(0.0164,0.0146),
                          h=c(0.448, 0.346), h.sd=c(0.04, 0.0415))

#Check r & h
if(prelim)
{
  WS.r=with(List_white.shark,data.frame(Scen=rep(c('S1','S2'),each=1e4),r=c(rnorm(1e4,r[1],r.sd[1]),rnorm(1e4,r[2],r.sd[2]))))
  GN.r=with(List_greynurse.shark,data.frame(Scen=rep(c('S1','S2'),each=1e4),r=c(rnorm(1e4,r[1],r.sd[1]),rnorm(1e4,r[2],r.sd[2]))))
  p_r=rbind(WS.r%>%mutate(Species='White shark'),GN.r%>%mutate(Species='Greynurse'))%>%
        ggplot(aes(r,fill=Scen))+
        geom_histogram(position = "dodge")+
        facet_wrap(~Species,ncol=1)+
    ggtitle('r')+theme_PA()
  
  WS.h=with(List_white.shark,data.frame(Scen=rep(c('S1','S2'),each=1e4),h=c(rnorm(1e4,h[1],h.sd[1]),rnorm(1e4,h[2],h.sd[2]))))
  GN.h=with(List_greynurse.shark,data.frame(Scen=rep(c('S1','S2'),each=1e4),h=c(rnorm(1e4,h[1],h.sd[1]),rnorm(1e4,h[2],h.sd[2]))))
  
  p_h=rbind(WS.h%>%mutate(Species='White shark'),GN.h%>%mutate(Species='Greynurse'))%>%
        ggplot(aes(h,fill=Scen))+
        geom_histogram(position = "dodge")+
        facet_wrap(~Species,ncol=1)+
    ggtitle('h')+theme_PA()
  
  ggarrange(p_r,p_h,nrow=1,ncol=2,common.legend = TRUE) 
  ggsave(handl_OneDrive(file.path(hndl,'r and h.tiff')),width = 8,height = 6, dpi = 300, compression = "lzw")
  
}

fn.predlog=function(pars) 1/(1+exp(-log(19)*((dat$x-pars[1])/pars[2]))) #Terry's
fn.predlog1=function(pars) 1/(1+exp(pars[1]*(dat$x-pars[2])))  #SS
fn.fit.log.infl=function(pars)
{
  pred= fn.predlog1(pars)
  return(sum((dat$y-pred)^2))
}
fn.age.mat.per=function(d,mat.per=0.1)
{
  eig=0:mean(d$Max.age.F)
  TLo=d$Lzero*d$a_FL.to.TL+d$b_FL.to.TL
  TL=TLo+(d$Growth.F$FL_inf*d$a_FL.to.TL+d$b_FL.to.TL-TLo)*(1-exp(-d$Growth.F$k*eig))
  Maturity=1/(1+exp(-log(19)*((TL-d$TL.50.mat)/(d$TL.95.mat-d$TL.50.mat))))
  mature.percent=TL[which(abs(Maturity - mat.per) == min(abs(Maturity - mat.per)))]
  age.percent.mature=log((1-((mature.percent-TLo)/(d$Growth.F$FL_inf*d$a_FL.to.TL+d$b_FL.to.TL-TLo))))/(-d$Growth.F$k)
  return(age.percent.mature)
}

#Create list of parameters
List.sp=vector('list',N.sp)
names(List.sp)=Keep.species
Lista.sp.outputs=list(Keep.species)
names(Lista.sp.outputs)='all species'
RESILIENCE=List.sp
List.sp <- imap(List.sp, ~ list(Name = .y))
for(i in 1:N.sp)
{
  RESILIENCE[[i]]="verylow"
  
  LH=LH.data%>%filter(SPECIES==names(Keep.species)[i])
  Max_Age_max=LH$Max_Age_max
  if(is.na(Max_Age_max)) Max_Age_max=LH$Max_Age*Max.Age.up.Scaler
  if(Keep.species[i]=="grey nurse shark") 
  {
    FINALBIO=c(0.20, 0.95)
    STARTBIO=c(0.95, 1.00)
    AgeMat=c(6,6)
    Mmean=c(0.08,0.09)
    Klow=c(221,221)
    Kup=c(2000,2000)
    bmsyk=c(0.62, 0.62)
    r=List_greynurse.shark$r
    r.sd=List_greynurse.shark$r.sd
    h.mean=List_greynurse.shark$h
    h.sd=List_greynurse.shark$h.sd
    Ln_R0_max=rep(4,2)
    Ln_R0_min=rep(0.01,2)
  }
  if(Keep.species[i]=="white shark") 
  {
    FINALBIO=c(0.20, 0.95)
    STARTBIO=c(0.95, 1.00)
    AgeMat=round(rep(mean(c(9,17)),2))
    Mmean=c(0.097,0.073)
    Klow=c(300,300)
    Kup=c(3000,3000)
    bmsyk=c(0.53, 0.53)
    r=List_white.shark$r
    r.sd=List_white.shark$r.sd
    h.mean=List_white.shark$h
    h.sd=List_white.shark$h.sd
    h.sd[h.sd>0.1]=0.1
    Ln_R0_max=rep(1,2)
    Ln_R0_min=rep(-5,2)
  }
  
  List.sp[[i]]=list.append(List.sp[[i]],
                           pup.sx.ratio=0.5,
                           Growth.F=data.frame(k=LH$K,FL_inf=LH$FL_inf,to=LH$to,k.sd=LH$k.sd,FL_inf.sd=LH$FL_inf.sd),
                           Growth.M=data.frame(k=LH$male_K,FL_inf=LH$male_FL_inf),
                           Growth.CV_old=0.05,
                           Growth.CV_young=0.15,
                           Max.age.F=c(LH$Max_Age,Max_Age_max),
                           Fecundity=with(LH,c(Fecu_min,Fecu_max)),
                           Fecu_type_SS=LH$Fecu_type_SS,
                           Fecu_a=LH$Fecu_a,
                           Fecu_b=LH$Fecu_b,
                           TL.50.mat=LH$TL.50.mat,
                           TL.95.mat=LH$TL.95.mat,
                           Breed.cycle=with(LH,c(Cycle,Cycle_max)),
                           Lzero=LH$LF_o,
                           a_FL.to.TL=LH$a_FL.to.TL,
                           b_FL.to.TL=LH$b_FL.to.TL,
                           TLmax=LH$Max.TL,
                           Nblock_Patterns=0,
                           BwT=LH$b_w8t,
                           AwT=LH$a_w8t,
                           BwT.M=LH$male_b_w8t,
                           AwT.M=LH$male_a_w8t,
                           FINALBIO=FINALBIO,
                           STARTBIO=STARTBIO,
                           SS3.estim.growth.pars=FALSE)
  
  List.sp[[i]]$Sens.test=list(DBSRA=data.frame(Scenario=c('S1','S2'))|>
                                          mutate(Species=Keep.species[i],
                                                 AgeMat=AgeMat,
                                                 Mmean=Mmean,
                                                 Msd=rep(0.01,2),
                                                 Klow=Klow,
                                                 Kup=Kup,
                                                 fmsy.m=rep(0.41,2),
                                                 bmsyk=bmsyk,
                                                 Sims=rep(nsims,2)),
                              CMSY=data.frame(Scenario=c('S1','S2'))|>
                                          mutate(r=r,
                                                 r.sd=r.sd,
                                                 r.prob.min=rep(0.001,2),
                                                 r.prob.max=rep(0.9999,2),
                                                 Klow=Klow,
                                                 Kup=Kup,
                                                 Proc.error=rep(0.001,2),
                                                 Sims=rep(nsims,2)),
                              SS3=data.frame(Scenario=c('S1','S2'))|>
                                          mutate(Model='SSS',
                                                 Mmean=rep(mean(Mmean),2),
                                                 Msd=rep(0.01,2),
                                                 Final.dpl=rep(mean(FINALBIO),2),
                                                 Steepness=h.mean,
                                                 Steepness.sd=h.sd,
                                                 F_ballpark=rep(0.001,2),
                                                 use_F_ballpark=rep(FALSE,2),
                                                 Sims=rep(nsims.SS,2),
                                                 Ln_R0_min=Ln_R0_min,
                                                 Ln_R0_max=Ln_R0_max,
                                                 SR_type=rep(3,2)))
  
  #Get maturity slope and inflection for SS3
  set.seed(666)
  dat=data.frame(x=seq(floor(with(LH,(LF_o*a_FL.to.TL+b_FL.to.TL))),ceiling(List.sp[[i]]$TLmax)))%>%
    mutate(y=with(LH,1/(1+exp(-log(19)*((x-TL.50.mat)/(TL.95.mat-TL.50.mat))))),
           x=base::jitter(x,5),
           y=base::jitter(y,5),
           y=ifelse(y<0,0,ifelse(y>1,1,y)))
  fit=nlminb(start=c(-1,LH$TL.50.mat), objective=fn.fit.log.infl)   
  dd=fit$par
  names(dd)=c('slope','inflection')
  List.sp[[i]]$TL.mat.inf.slope=dd
  # plot(dat$x,dat$y,main=names(List.sp)[i])
  # lines(dat$x,fn.predlog1(fit$par),col=2,lwd=2)
  rm(dat,dd)
  
  #Get selectivity p1 and p2 for SS3 (set at maturity ogive)
  List.sp[[i]]$Logistic.selectivity=c(p1=LH$TL.50.mat, p2=LH$TL.95.mat)
}
#Get age at first maturity
for(i in 1:N.sp) List.sp[[i]]$First_Mature_Age=fn.age.mat.per(d=List.sp[[i]])


#---4. Catch-only assessments --------------------------------------
Catch.only.species=Catch.only.species_display=Keep.species
#Catch.only.species_display=Catch.only.species
#Catch.only.species_only.ktch=Keep.species

#Execute Catch only function  
dcatch <- NULL
fn.source1("Apply_catch only assessments.R")  #~60 mins per species (DBSRA, CMSY & SSS, 1 scenario)



#---5. Convert MSY to numbers --------------------------------------

#White shark reported size of caught whites, TL in metres (from Steve Taylor)
Rep.TL=c(5.2,4.88,4.88,4.6,4.5,4.42,4.3,4.27,4.27,4,3.96,3.7,3.66,3.66,3.5,3.5,3.4,3.35,3.05,3.05,3.05,3,3,3,3,3,
         3,3,3,3,3,3,2.74,2.74,2.7,2.5,2.5,2.5,2.4,2.4,2.29,2.13,2.1,2,2,2,2,1.83,1.8,1.8,1.74,1.6,1.55,1.52,1.5,1.47,
         1.41,1.37,1.3,1.25,1.22,1.2,1.2,1.2,0.92)*100

#get length comps from onboard observers
Length.comps=vector('list',N.sp)
names(Length.comps)=Keep.species
for(i in 1:N.sp)
{
  this.one=capitalize(Keep.species[i])
  files <- list.files(path = paste(Dat.repository,this.one,sep=""), pattern = "*.csv", full.names = T)
  file.names <- list.files(path = paste(Dat.repository,this.one,sep=""), pattern = "*.csv", full.names = F)
  removE <- c(".csv", paste(this.one,"_",sep=''), this.one)
  file.names <- gsub("^\\.","",str_remove_all(file.names, paste(removE, collapse = "|")))
  id=grep(paste(c('Size_composition_West','Size_composition_Zone'),collapse='|'),file.names)
  file.names=file.names[id]
  files=files[id]
  getfiles=vector('list',length(files))
  for(g in 1:length(getfiles)) getfiles[[g]]=read.csv(files[g])
  Length.comps[[i]]=do.call(rbind,getfiles)%>%
                      mutate(TL=FL*List.sp[[i]]$a_FL.to.TL+List.sp[[i]]$b_FL.to.TL)%>%
                      filter(TL<List.sp[[i]]$TLmax)%>%
                      pull(TL)
  if(this.one=="White shark") Length.comps[[i]]=c(Length.comps[[i]],Rep.TL)
}

#get MSY estimates
MSY.estimates=read.csv(handl_OneDrive(file.path(hndl,'Table 4. Catch.only_catch_vs_MSY_all species.csv')))



#Run Monte Carlo simulations
get.numbers.from.MSY=function(n_sim, msy_median, msy_cv, obs_lengths_cm,
                              log_a_mean, log_a_sd, b_mean, b_sd, rho_ab= -0.97,
                              draw.correlated.weight=FALSE, binwidth,
                              TTL.size, AXS.size)
{
  set.seed(42)
  
  # MSY estimate (tonnes) 
  msy_sdlog  <- sqrt(log(1 + msy_cv^2))
  msy_draws_t <- rlnorm(n_sim, meanlog = log(msy_median), sdlog = msy_sdlog)
  
  
  # 2. MONTE CARLO SIMULATION
  # Storage vectors
  mean_weight_kg <- numeric(n_sim)
  n_msy_draws    <- numeric(n_sim)
  #Draw from multivariate (not needed, it yields the same pattern)
  if(draw.correlated.weight)
  {
    cov_ab  <- rho_ab * log_a_sd * b_sd
    lw_vcov <- matrix(c(log_a_sd^2, cov_ab,
                        cov_ab,     b_sd^2), nrow = 2, byrow = TRUE)
    lw_draws    <- mvrnorm(n = n_sim, mu = c(log_a_mean, b_mean), Sigma = lw_vcov)
    log_a_draws <- lw_draws[, 1]
    b_draws     <- lw_draws[, 2]
  }else  #not correlated
  {
    log_a_draws <- rnorm(n_sim, mean = log_a_mean, sd = log_a_sd)
    b_draws     <- rnorm(n_sim, mean = b_mean, sd = b_sd)
  }
  for (i in seq_len(n_sim))
  {
    # 1. Non-parametric bootstrap of the catch length distribution
    # (Captures sampling uncertainty in your observed catch composition)
    boot_lengths <- sample(obs_lengths_cm, size = length(obs_lengths_cm), replace = TRUE)
    
    # Optional: Add uniform jitter within bin width (+/- 10 cm) if using binned data
    boot_lengths <- boot_lengths + runif(length(boot_lengths), min = -10, max = 10)
    
    # 2. Convert every bootstrapped fish to weight (kg) BEFORE averaging
    boot_weights_kg <- exp(log_a_draws[i]) * (boot_lengths ^ b_draws[i])
    
    # 3. Calculate mean individual weight for this iteration
    mean_weight_kg[i] <- mean(boot_weights_kg)
    
    # 4. Divide MSY (converted from tonnes to kg) by mean individual weight
    n_msy_draws[i] <- (msy_draws_t[i] * 1000) / mean_weight_kg[i]
  }
  
    # 3. SUMMARY OUTPUTS
  q_n <- quantile(n_msy_draws, probs = c(0.025, 0.20, 0.50, 0.80, 0.975))
  summary_table <- data.frame(
    Metric = c("MSY (tonnes)", "Mean Individual Weight (kg)", "Sustainable Take (Individuals/yr)"),
    Median = c(median(msy_draws_t), median(mean_weight_kg), q_n["50%"]),
    Mean   = c(mean(msy_draws_t), mean(mean_weight_kg), mean(n_msy_draws)),
    L95    = c(quantile(msy_draws_t, 0.025), quantile(mean_weight_kg, 0.025), q_n["2.5%"]),
    U95    = c(quantile(msy_draws_t, 0.975), quantile(mean_weight_kg, 0.975), q_n["97.5%"]),
    L60    = c(quantile(msy_draws_t, 0.20),  quantile(mean_weight_kg, 0.20),  q_n["20%"]),
    U60    = c(quantile(msy_draws_t, 0.80),  quantile(mean_weight_kg, 0.80),  q_n["80%"]))
  
  #Plot distribution of numbers
  dens <- density(n_msy_draws, from = 0, n = 2048)
  dens_df <- data.frame(x = dens$x, y = dens$y)
  dens_95 <- subset(dens_df, x >= q_n["2.5%"] & x <= q_n["97.5%"])
  dens_60 <- subset(dens_df, x >= q_n["20%"]  & x <= q_n["80%"])
  x_max <- quantile(n_msy_draws, 0.995)
  N.tar=q_n["50%"]*COM.target
  N.thr=q_n["50%"]*COM.threshold
  N.lim=q_n["50%"]*COM.limit
  p_msy_num <- ggplot(dens_df, aes(x = x, y = y)) +
    geom_area(data = dens_95, fill = "grey60", alpha = 0.2) +
    geom_area(data = dens_60, fill = "grey20", alpha = 0.2) +
    geom_line(linewidth = 0.7, colour = "black") +
    geom_vline(xintercept = N.tar, linetype = "dashed", linewidth = 0.9, colour = col.Target) +
    geom_vline(xintercept = N.thr, linetype = "dashed", linewidth = 0.9, colour = col.Threshold) + 
    geom_vline(xintercept = N.lim, linetype = "dashed", linewidth = 0.9, colour = col.Limit) +
    scale_x_continuous(limits = c(0, x_max), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Annual sustainable take (numbers per year)", y = "Density",
         title = sprintf("Median: %.0f (60%% CI: %.0f–%.0f; 95%% CI: %.0f–%.0f)",
                         q_n["50%"], q_n["20%"], q_n["80%"], q_n["2.5%"], q_n["97.5%"])) +
    theme_PA(Ttl.siz=TTL.size,axs.T.siz=AXS.size, axs.t.siz=12) +
    theme(plot.margin = unit(c(0.5, 0.5, 0.2, 0.2), "cm"),
          axis.text.y  = element_blank(),
          axis.ticks.y = element_blank(),
          plot.title = element_text(hjust = 1))+
    geom_text_repel(data=data.frame(y=rep(0,3),x=c(N.tar,N.thr,N.lim)),aes(x,y,label=round(x)),
                    box.padding=1, min.segment.length=1)   
  
  #length.weight
  LW.pars <- data.frame(a = exp(log_a_draws), b = b_draws)
  TL.vec  <- seq(min(obs_lengths_cm),max(obs_lengths_cm),by=50)
  comb_df <- tidyr::crossing(LW.pars, TL = TL.vec) %>%
              mutate(Weight = a * (TL ^ b))
  p.len.wei<- comb_df %>%
            group_by(TL) %>%
            summarise(
              median   = median(Weight),
              lower.95 = quantile(Weight, 0.025),
              upper.95 = quantile(Weight, 0.975),
              lower.60 = quantile(Weight, 0.20),
              upper.60 = quantile(Weight, 0.80),
              .groups  = "drop")%>%
            ggplot( aes(x = TL, y = median)) +
            geom_ribbon(aes(ymin = lower.95, ymax = upper.95), fill = "grey60", alpha = 0.2) +
            geom_ribbon(aes(ymin = lower.60, ymax = upper.60), fill = "grey20", alpha = 0.2) +
            geom_line(linewidth = 0.9, colour = "steelblue") +
            scale_x_continuous(expand = c(0, 0)) +
            scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
            labs(x = "Total length (cm)", y = "Weight (kg)", title = "Length-weight") +
            theme_PA() +
            theme(plot.title = element_text(hjust = 0.5, size = 10),
                  plot.margin = unit(c(0.5, 0.5, 0.2, 0.2), "cm"))
 
  #length freq
  p.size.freq=data.frame(TL=obs_lengths_cm)%>%
    ggplot(aes(TL))+
    geom_histogram(binwidth = binwidth, fill='steelblue')+
    theme_PA()+
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          plot.margin = margin(4, 6, 4, 4))+
    scale_x_continuous(expand = c(0.02, 0.02)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08)))+
    labs(x = "Total length (cm)", y = "Count", title = "Catch length composition")
  
  p_combined <- p_msy_num + 
                inset_element(p.len.wei, left= 0.58, bottom = 0.59,
                              right= 0.99, top= 0.99, align_to = "panel")+
                inset_element(p.size.freq, left= 0.62, bottom = 0.23,
                              right= 0.98, top= 0.59, align_to = "panel")
  
  
  return(list(p_combined=p_combined, Summary=summary_table))
  
}
Store.MSY.numbers=vector('list',N.sp)
names(Store.MSY.numbers)=Keep.species
for(i in 1:N.sp)
{
  MSY.estims=MSY.estimates%>%filter(Species==capitalize(Keep.species[i]))
  msy_median=MSY.estims$MSY_Median
  SE.log=(log(MSY.estims$MSY_Upper.95) - log(MSY.estims$MSY_Lower.95))/(2*1.96) #lognormal approximation to CV
  msy_cv=sqrt(exp(SE.log^2)-1)
    
  Store.MSY.numbers[[i]]=get.numbers.from.MSY(n_sim = 10000,
                                               msy_median = msy_median,  
                                               msy_cv     =msy_cv,  
                                               obs_lengths_cm=Length.comps[[i]],
                                               log_a_mean = log(List.sp[[i]]$AwT),  # 'a' for cm -> kg
                                               log_a_sd   = 0.15,                   # Uncertainty on log(a)
                                               b_mean     = List.sp[[i]]$BwT,        
                                               b_sd       = 0.05,                   # Uncertainty on 'b'
                                               draw.correlated.weight=FALSE,
                                               binwidth=25,
                                              TTL.size=11,
                                              AXS.size=12) 
  Store.MSY.numbers[[i]]$Summary$Species=capitalize(Keep.species[i])
  
}
       

write.csv(do.call(rbind,map(Store.MSY.numbers, "Summary"))|>
            relocate(Species)|>
            mutate(across(where(is.numeric), ~ round(.x, digits = 0))),
          handl_OneDrive(file.path(hndl,'Table 5. Sustainable take in numbers.csv')),
          row.names=F)

plot_grid(plotlist= map(Store.MSY.numbers, "p_combined"), ncol= 1, align= "v",
          hjust=0,labels= capitalize(Keep.species),label_size = 16)
ggsave(handl_OneDrive(file.path(hndl,'Sustainable take in numbers.tiff')),width = 6,height = 9, dpi = 300, compression = "lzw")


#---6. Self-reported interactions --------------------------------------
Total.effort=read.csv(handl_OneDrive('Analyses/Data_outs/Annual.total.eff.hours.csv'))

Reported.ETPS=read.csv(handl_OneDrive('Analyses/Catch and effort/State of fisheries/2024-25/3.Table2.TEPS.csv'))
Reported.ETPS=Reported.ETPS|>
  filter(Species%in%c('Greynurse shark','White shark',"Australian Sea lion"))|>
  mutate(Species=case_when(Species=='Greynurse shark'~'Grey nurse shark',
                           Species=='Australian Sea lion'~'Australian sea lion',
                           TRUE~Species))%>%
  gather(Year,N,-c(SpeciesCode,Species))%>%
  mutate(Condition=sub("^[^.]*\\.[^.]*\\.", "", Year),
         Year=as.numeric(substr(gsub("^X|\\.[^.]*$", "", Year),1,4)))
  
p_reported=Reported.ETPS%>%
            #group_by(Species,Year)%>%
            #mutate(Total=sum(N,na.rm=T),
            #       Total=ifelse(Total==0,NA,Total))%>%
            ggplot(aes(Year,N,color=Condition))+
            geom_point(size=2.5)+
            facet_wrap(~Species, ncol=1, scales='free_y')+
            xlab('Financial year')+ylab('Reported number of interactions')+
            theme_PA()+ylim(0,NA)+
            theme(legend.position = 'top')+
              labs(color = "Release condition")
  #geom_point(aes(Year,Total),color=1)
p_eff=Total.effort%>%
        mutate(Year=as.numeric(substr(FINYEAR,1,4)))%>%
        filter(Year<=max(Reported.ETPS$Year))%>%
        ggplot(aes(Year,Total))+
        annotate("rect",
                 xmin = min(Reported.ETPS$Year), xmax = max(Reported.ETPS$Year),
                 ymin = -Inf, ymax = Inf,
                 fill = "grey85", alpha = 0.5) +
        geom_line(linetype = 'dotted',color='steelblue')+
        geom_point(size=1.1,color='steelblue')+
        xlab('Financial year')+ylab('km.gn.hours')+
        theme_PA(Ttl.siz=13,axs.t.siz=8,axs.T.siz=12)+ylim(0,NA)+labs(title = 'Fishing effort')

p_reported + 
  inset_element(p_eff, left= 0.5, bottom = 0.7,
                right= 0.99, top= 0.98, align_to = "panel")  

ggsave(handl_OneDrive(file.path(hndl,'Reported number of interactions.tiff')),width = 6,height = 9, dpi = 300, compression = "lzw")
