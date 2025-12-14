#### CLEAN WORKING ENVIRONMENT #############################################
rm(list=setdiff(ls(), c()))

## load the package:
library(crmPack)

###Array job to create different priors for calibration

task_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))

# Build table

sigma2w_v <- 10^-5# c(10^-6, 10^-5, 10^-4, 10^-3, 10^-2, 10^-1, 1,2)
sigma2betaW_v <- 0.001#seq(0.001,2,by = 0.001)

df <- data.frame(expand.grid(sigma2w_v, sigma2betaW_v))
colnames(df) <- c("sigma2w_v", "sigma2betaW_v")

sigma2wp = df$sigma2w_v[task_id]
sigma2betaW = df$sigma2betaW_v[task_id]

### Data preparation - values taken from supplementary material BTZ043 #####

doseGrid <- seq(250, 1750, by = 250)

######## 1st stage #########################

Bdose <- c(0.0146,0.0138,0.0195,0.0206,0.0116,0.0193,0.0167) #in first stage for control and all ordered doses

upper_ci_1ststage_actdose <- c(0.0280,0.0262,0.0318,0.0384,0.0239,0.0316,0.0269)-Bdose

n <- rep(3, length(upper_ci_1ststage_actdose))

sd_1ststage <- (upper_ci_1ststage_actdose)*sqrt(n)


#########fit a linear model for dose-response

linear_model1 <- lm(Bdose~doseGrid) 

######## 2nd stage #######################

Bdose2ndtsage <- c(0.028,0.012,0.015,0.013)  #in second stage for control, 250,500,750

upper_ci_2ndstage <- c(0.035,0.017,0.019,0.018)-Bdose2ndtsage

patientsdose <- c(9,15,13,16)

sd_2ndstage <- upper_ci_2ndstage*sqrt(patientsdose)

dose2ndstage <- c(250,500,1000)

##################

targetbmk <- as.numeric((coef(linear_model1)[1]+coef(linear_model1)[2]*mean(doseGrid)))

targetbmk_sd <- 0.0035 #set a value to have a range of plausible accetable efficacy targets

targetl = round(targetbmk-targetbmk_sd,4)
targetu = round(targetbmk+targetbmk_sd,4)

sigma2w <- mean(c(sd_1ststage,sd_2ndstage)) #standard deviation used to generate the data

# Parameters for simulations #####
##  get the model and prior for the parameters:
emptyData <- Data(doseGrid=doseGrid)

targettoxu <- 0.1
model<-LogisticIndepBeta(binDLE=c(0.03,0.3),
                         DLEweights=c(3,3),
                         DLEdose=c(250,2000),
                         data=emptyData)

model@phi1
model@phi2
model@Pcov

##  Create the joint dose-tox/biomarker model:

dualmodel <- DualEndpointRW(  sigma2betaW=sigma2betaW,
                              sigma2W=sigma2wp,
                              rho=c(a=1, b=1),
                              refDose=1,
                              mu=c(model@phi1, log(model@phi2)),
                              Sigma=model@Pcov,
                              smooth="RW1",
                              useLogDose = TRUE)

#rule for allocating the next dose

ncrm1 <- NextBestDualEndpoint(target = c(targetl, targetu),
                              scale="absolute",
                              overdose = c(0.1, 1),
                              maxOverdoseProb = 0.5)

# stop1 <- StoppingPatientsNearDose(nPatients = 9,
#                                   percentage = 0.2)

stop4 <- StoppingMinPatients(nPatients =33)
stopRule <-  stop4

increments <- IncrementsRelative(intervals= c(250),
                                 increments= c(1))

emptyDualData <- DataDual(doseGrid=emptyData@doseGrid)

design1 <- DualDesign(model=dualmodel,
                      stopping=stopRule,
                      increments=increments,
                      nextBest=ncrm1,
                      cohortSize=CohortSizeConst(size=3),
                      data=emptyDualData,
                      startingDose=250) 

## define scenarios:

## for tox: just probit model again
#True MTD = 2000
scen1 <- function(dose, alpha = model@phi1,beta=model@phi2)
{
  (exp(alpha + beta * log(dose)))/(1 + exp(alpha + beta *log(dose)))        
}

scen1(doseGrid)

#True MTD = 1000
scen2 <- function(dose, alpha = model@phi1,beta=model@phi2)
{
  tox <- (exp(alpha + 1.1*beta * log(dose)))/(1 + exp(alpha + 1.1*beta *log(dose)))*(dose<=1000)+(-0.4+(0.5/(1000))*(dose))*(dose>1000)#(exp(alpha + 1.2*beta * log(dose[i])))/(1 + exp(alpha + 1.2*beta *log(dose[i])))
  return(tox)
}

scen2(doseGrid)

## and this one shall be less toxic:

#True MTD = 1500
scen3 <- function(dose, alpha = model@phi1,beta=model@phi2)
{
  tox <- (exp(alpha + 1.03*beta * log(dose)))/(1 + exp(alpha + 1.03*beta *log(dose)))*(dose<=1500)+(-0.5+(0.4/(1000))*(dose))*(dose>1500)#(exp(alpha + 1.1*beta * log(dose[i])))/(1 + exp(alpha + 1.1*beta *log(dose[i])))
  return(tox)     
}

scen3(doseGrid)

coef(linear_model1)[1] #c1

coef(linear_model1)[2] #c2

## generic function for biomarker - change from baseline at day 14 in TTP:
scenarioBiomarker1 <- function(dose,c1=0.0152,c2=1.342857e-06, 
                               B=1)
{
  m <- (c1+c2*mean(dose)*B)*(dose!=100)+0*(dose==100)
  return(m)  
}

scenarioBiomarker2 <- function(dose,c1=0.0152,c2=1.342857e-06, B=4*2)
{
  m <-(c1+c2*mean(dose)+c2*(dose-1000)*B)*(dose!=100)+0*(dose==100)
  return(m) 
}


scenarioBiomarker3 <- function(dose,c1=0.0152,c2=1.342857e-06,  B=8*2)
{
  m <-(c1+c2*mean(dose)+c2*(dose-500)*B)*(dose!=100)+0*(dose==100)
  return(m) 
}

scenarioBiomarker4 <- function(dose,c1=0.0152,c2=1.342857e-06,  B=10*2)
{
  m <-(c1+c2*mean(dose)+c2*(dose-250)*B)*(dose!=100)+0*(dose==100)
  return(m) 
}

scenarioBiomarker5 <- function(dose,c1=0.0152,c2=1.342857e-06, B=3*2)
{
  m <-(c1+c2*mean(dose)+c2*(dose-1500)*B)*(dose!=100)+0*(dose==100)
  return(m) 
}

scenarioBiomarker6 <- function(dose,c1=0.0152,c2=1.342857e-06, B=1*2)
{
  m <-(0)*(dose!=100)+0*(dose==100)
  return(m) 
}

## run simulations:
rho <- 0 #correlation between biomarker and toxicity endpoints
nsim <- 1000

set.seed(94)

#Toxicity scenarios
scPh1<- c(scen1, scen2, scen3) 
#Biomarker scenarios
scPh2<- c(scenarioBiomarker1, scenarioBiomarker5, scenarioBiomarker2,scenarioBiomarker3, scenarioBiomarker4, scenarioBiomarker6)
namesph2 <- c("FlatBiom", "VeryLowBiom", "LowBiom", "ModerateBiom", "HighBiom", "Null")

doseatbmk5 <- c(250,1500,1000,500,250,250) #correct dose in each bmk scenario at targetbmk
rightdoseph2allsafe <- c(250,1250,750,500,250,250) #safe dose in each bmk scenario at targetl
truemtd <- c(1750,1000,1500) #true MTD for each Toxicity scenarios

sum_table <- sum_table_doses <- list()

alpha <- 0.05 #alpha level used in the Dunnet test
n=14 #sample size for each active arm
n0 = 11 #sample size for the control arm
ntot = n*3 #total sample size

s=3 #Indicates which toxicity scenario from scPh1 <- c(scen1, scen2, scen3)

scenarios <- scPh2 #all biomarker scenarios

sum_table[[s]] <- matrix(NA, nrow=length(scenarios), ncol = 11+ length(doseGrid))
sum_table_doses[[s]] <-  matrix(NA, nrow=length(scenarios), ncol = length(doseGrid)*3)
mtdall <- NULL

#### 

for(j in 1:length(scenarios)){
  
  set.seed(94)
  
  stopPh1 <- rejstepDun_atleastone <- rejstepDun_all <- rejstepDun_atleastonerange <- rejstepDun_allrange <-rejstepDun_atbmk5 <-  vector(length=nsim)
  optim_dose <-mtd <- medstepDun <- prop_selmtd <- ss_phI <- rep(NA, length=nsim)
  numpatients_dose_PhI <- dose_PhI <- dose_PhII <-  rej_dose_PhII <- matrix(0, nrow=nsim, ncol = length(doseGrid))
  elig_dosePhII <- matrix(0, nrow=nsim, ncol = length(doseGrid))
  
  for(i in 1:nsim){
    
    doses = c(100, doseGrid) #add dose 100 as control dose
    
    #### Phase I
    
    sims1 <- simulate(design1, 
                      nsim=1,
                      trueTox=scPh1[s][[1]],
                      trueBiomarker=scPh2[j][[1]],
                      args=list(alpha=model@phi1, beta=model@phi2, 
                                c1=formals(scPh2[j][[1]])$c1, 
                                c2=formals(scPh2[j][[1]])$c2, 
                                B=formals(scPh2[j][[1]])$B),
                      
                      sigma2W=(sigma2w)^2,
                      rho=rho,
                      mcmcOptions=McmcOptions(),
                      startingDose=250,
                      parallel=TRUE)
    
    sum1 <- summary(sims1,
                    trueTox=scPh1[s][[1]],
                    trueBiomarker=scPh2[j][[1]])
    
    ## numerical summaries
    data <- sims1@data
    datadose <- data[[1]]@x
    TTP_data <- data[[1]]@w
    datadose_assigned <- unique(datadose[order(datadose)])
    
    fittox <- sum1@meanFit$average
    fitbmk <- sum1@meanBiomarkerFit$average
    
    #doses that are safe
    elig_dosessafe <- sum1@doseGrid[which(fittox <= targettoxu)]
    #MTD 
    mtd[i] <- max(datadose[datadose %in% elig_dosessafe])
    #proportion of selection of MTD
    prop_selmtd[i] <- sum(datadose==mtd[i])/length(datadose)
    #how many times each dose has been allocated to patients
    table_doses <- table(datadose)
    #save which doses have been assigned
    dose_PhI[i, match(names(table_doses), doseGrid)] <- rep(1, length(names(table_doses)))
    #save how many patients in each dose have been assigned to
    numpatients_dose_PhI[i, match(names(table_doses), doseGrid)] <- table_doses
    #total number of patients in Phase I
    ss_phI[i] <- length(datadose)
    
    #doses that meet the bmk target constraint
    elig_dosesbmk <- sum1@doseGrid[which(fitbmk >= targetl & fitbmk <= targetu)]
    #if no dose is in between target interval, then take min dose that is above lower bound
    if(length(elig_dosesbmk)==0){ elig_dosesbmk <- sum1@doseGrid[(min(which(fitbmk>targetl)))]}
    
    #assigned doses that are safe and meet the bmk criteria
    elig_dosesbmkandsafe <- datadose_assigned[(datadose_assigned %in% elig_dosessafe) & (datadose_assigned %in% elig_dosesbmk)]
    #if there is no dose with target bmk level, then take max that is safe
    if(length(elig_dosesbmkandsafe)==0){elig_dosesbmkandsafe <- mtd[i]}
    
    ####Phase II ####
    if(!is.na(mtd[i])& is.finite(mtd[i])){
      
      #save the optimal dose: min dose that is safe and active
      optim_dose[i] <- min(elig_dosesbmkandsafe)
      
      #take doses that are active and safe
      doses_f = elig_dosesbmk[elig_dosesbmk %in% elig_dosessafe]
      doses_f <- doses_f[which(doses_f <= (mtd[i]))]
      
      #if no doses than take those that are safe
      if(length(doses_f)==0){doses_f = datadose_assigned[(datadose_assigned %in% elig_dosessafe)]}
      
      #add placebo
      doses_f = c(100, doses_f)
      
      #if more than 4 dose (control included) than take the first 4
      if(length(doses_f)>=4){
        doses_f = doses_f[c(1,2,3,4)]
        
      } 
      
      #generate the data for the second Phase
      
      dose = c(rep(100,n0), rep(doses_f[-1], each = ceiling(ntot/length(doses_f[-1]))))
      
      prob_tox =  c(rep(0.01,n0), rep(fittox[ match(doses_f[-1], doseGrid)], 
                                      each = ceiling(ntot/length(doses_f[-1]))))
      
      dose_PhII[i, match(doses_f[-1], doseGrid)] <-rep(1, length(doses_f[-1]))
      
      mean_w <- scPh2[j][[1]](dose)
      
      TTP <- rnorm(length(dose), mean = mean_w, sd = sigma2w)
      
      y <- rbinom(length(dose), 1,prob = prob_tox)
      
      dataexp = data.frame(dose, TTP, y)
      
      #combine also PhI data
      dataexp_phI = data.frame(dose = datadose[datadose %in% dataexp$dose], 
                               TTP = TTP_data[datadose %in% dataexp$dose],
                               y = data[[1]]@y[datadose %in% dataexp$dose])
      
      #all data
      
      dataexp = rbind(dataexp, dataexp_phI)
      
      # re-update the model with all data to obtain posterior mean estimate of bmk at each dose
      
      dataAllF <- DataDual(x=dataexp$dose,
                           w=dataexp$TTP,
                           y=dataexp$y,
                           doseGrid=unique(dataexp$dose))
      
      samples <-  crmPack::mcmc(data=dataAllF, model = dualmodel, 
                                options=McmcOptions(burnin=100,step=2,samples=2000))
      
      mean_bmk <- apply(samples@data$betaW,2, mean)
      
      ##### Dunnett step down procedure 2nd stage ######
      
      p_values <- NULL
      
      for(t in 2:(length(doses_f))){
        
        x <- assign(paste0("dose", t, "1"), dataexp[dataexp$dose %in% (c(doses_f[1],doses_f[t])),])
        
        ttestp <-  t.test(TTP~as.factor(dose), data= x,
                          alternative = "less", mu = 0,
                          conf.level = 1-alpha)$p.value
        
        pv <- assign(paste0("t.test", t), ttestp)
        
        p_values <- c(p_values,pv )
        
      }
      
      rej <- rep(FALSE, length(p_values))
      
      #starting from highest dose and go down
      
      rej[which(p_values<alpha)] <- TRUE
      
      rejT <- length(rej)
      
      while(rej[rejT] && rejT > 0 && (mean_bmk[rejT+1]>= targetl & mean_bmk[rejT+1] <= targetu)){
        
        
        rej_dose_PhII[i, match(doses_f[rejT+1], doseGrid)] <- 1
        medstepDun[i] <- doses_f[rejT+1]
        
        if(medstepDun[i] == doseatbmk5[j] & medstepDun[i] <= truemtd[s]){
          rejstepDun_atbmk5[i] <- TRUE
        }
        
        if(medstepDun[i] >= rightdoseph2allsafe[j] & medstepDun[i] <= truemtd[s]){
          rejstepDun_atleastonerange[i] <- TRUE
        }
        
        rejT <- rejT-1
        
        if(sum(rej)>=1){
          rejstepDun_atleastone[i] <- TRUE
        }
        
        if(sum(rej)==length(rej)){
          rejstepDun_all[i] <- TRUE
        }
        
        
      }
      if(!is.na(medstepDun[i]) & medstepDun[i] >= rightdoseph2allsafe[j] & medstepDun[i] <= truemtd[s] & sum(rej)==length(rej)){
        rejstepDun_allrange[i] <- TRUE
      }
      
    }else {
      stopPh1[i] <- TRUE
    }
    
    
  }
  
  pow_atleastone_stepDun <- mean(rejstepDun_atleastone)
  pow_all_stepDun <- mean(rejstepDun_all)
  pow_atleastonerange_stepDun <- mean(rejstepDun_atleastonerange)
  pow_allrange_stepDun <- mean(rejstepDun_allrange)
  pow_atbmk5_stepDun <- mean(rejstepDun_atbmk5)
  med_stepDun <- mean(medstepDun[!is.na(medstepDun)])
  mtd_phI <-  mean(mtd[!is.na(mtd) & is.finite(mtd)])
  optm_dose <- mean(optim_dose[!is.na(optim_dose)])
  prop_selmtd_phI <- mean(prop_selmtd[!is.na(prop_selmtd)])
  p_dose_PhI <- apply(dose_PhI,2,mean, na.rm = TRUE)
  p_dose_PhII <- apply(dose_PhII,2,mean, na.rm = TRUE)
  avgnumpatients_dose_PhI <- apply(numpatients_dose_PhI,2,mean, na.rm = TRUE)
  p_rej_dose_PhII <- apply(rej_dose_PhII, 2, mean, na.rm=TRUE)
  ess_phI <- mean(ss_phI[!is.na(ss_phI)])
  earlystopPhI <- mean(stopPh1)
  
  sum_table[[s]][j,] <- c(pow_atleastone_stepDun,
                          pow_all_stepDun,
                          pow_atleastonerange_stepDun,
                          pow_allrange_stepDun,
                          pow_atbmk5_stepDun,
                          med_stepDun,
                          p_rej_dose_PhII,
                          mtd_phI,
                          prop_selmtd_phI,
                          optm_dose,
                          ess_phI,
                          earlystopPhI)
  
  sum_table_doses[[s]][j,] <- c(p_dose_PhI,
                                avgnumpatients_dose_PhI,
                                p_dose_PhII)
  
  write.csv(rej_dose_PhII, paste0("rej_dose_PhIIBDEM_TDULtwicks_variabilitysigma2W", 
                                  round(sigma2w,3), "_scen", s, 
                                  "_biomscen", j,
                                  "PhI_nsim", nsim, Sys.Date(),".csv"))
  
  mtdall <- cbind(mtdall,mtd)
  
}
colnames(mtdall) <- namesph2

write.csv(mtdall, paste0("mtdBDEM_TDULtwicks_variabilitysigma2W", round(sigma2w,3), "_scen", s, 
                         "PhI_nsim", nsim, Sys.Date(),".csv"))


colnames(sum_table[[s]]) <- c("pow_atleastone_stepDun",
                              "pow_all_stepDun",
                              "pow_atleastonerange_stepDun",
                              "pow_allrange_stepDun",
                              "pow_atbmk5_stepDun",
                              "med_stepDun",
                              paste0("P(rej ", doseGrid, ")"),
                              "mtd_phI",
                              "prop_selmtd_phI",
                              "optim_dose",
                              "ess_phI",
                              "earlystopPhI")

colnames(sum_table_doses[[s]]) <- c(paste0(doseGrid, "PhI"),
                                    paste0(doseGrid, "avgnumpatientsPhI"),
                                    paste0(doseGrid, "PhII"))

rownames(sum_table[[s]]) <- namesph2

rownames(sum_table_doses[[s]]) <- namesph2

write.csv(sum_table[[s]], paste0("DoubleTest_resultsBDEM_TDULtwicks_sigma2W", sigma2wp,"_sigma2beta", sigma2betaW,  "_scen", s, "PhI_nsim", nsim, Sys.Date(),".csv"))
write.csv(sum_table_doses[[s]], paste0("DoubleTest_ProbBDEM_TDULtwicks_sigma2W", sigma2wp,"_sigma2beta", sigma2betaW,  "_scen", s, "PhI_nsim", nsim, Sys.Date(),".csv"))


