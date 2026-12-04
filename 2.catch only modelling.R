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
nsims=1e4    #1e4
nsims.SS=500  #500
modify.r_k_bounds.for.convergence=TRUE
CMSY.method="Haddon"
Tar.prop.bmsny=1.2
Biomass.threshold="Bmsy"
Minimum.acceptable.blim=0.2
Lim.prop.bmsy=0.5
do.parallel.SSS=TRUE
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
    print(paste("extract r prior ","--",List.sp[[l]]$Name))
    PATH=handl_OneDrive(file.path(hndl,capitalize(List.sp[[l]]$Name),'demography'))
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
    print(paste("plot M derived for each estimator","--",List.sp[[l]]$Name))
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
    hndl.dummy=file.path(handl_OneDrive(hndl),capitalize(List.sp[[l]]$Name),"demography")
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
    print(paste("extract steepness value ","--",List.sp[[l]]$Name))
    PATH=handl_OneDrive(file.path(hndl,capitalize(List.sp[[l]]$Name),'steepness'))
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

#Execute Catch only function  #ACA
dcatch <- NULL
fn.source1("Apply_catch only assessments.R")  #~60 mins per species (DBSRA, CMSY & SSS, 1 scenario)
