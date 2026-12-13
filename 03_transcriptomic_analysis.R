# Run once per cohort on prepared, log2-scale expression and clinical data.
library(survival)
a <- commandArgs(TRUE)
if (length(a)!=3 || !a[1] %in% c("SEQC","Kocak")) stop("Usage: Rscript 03_transcriptomic_analysis.R SEQC|Kocak input.tsv OUT_DIR")
d <- read.delim(a[2], na.strings=c("NA",""), check.names=FALSE)
genes <- c("CELF2","USP6NL")
features <- c("INSS4","Age18","MYCN_amp", if (a[1]=="SEQC") "HighRisk")
endpoints <- c("EFS","OS")
times <- paste0(endpoints,"_days")
stopifnot(all(c("ID",genes,features,endpoints,times) %in% names(d)), !anyNA(d$ID), !anyDuplicated(d$ID))
for (v in c(features,endpoints)) stopifnot(all(na.omit(d[[v]]) %in% 0:1))
for (v in genes) stopifnot(all(is.finite(d[[v]])), sd(d[[v]])>0)
dir.create(a[3], recursive=TRUE, showWarnings=FALSE)
save_table <- function(x,name) write.table(x,file.path(a[3],paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
adjust <- function(x) transform(x, FDR=p.adjust(P,"BH"))
expr <- km <- cox <- list()
for (g in genes) {
  for (v in features) {
    x <- d[[g]][which(d[[v]]==1)]
    y <- d[[g]][which(d[[v]]==0)]
    expr[[length(expr)+1]] <- data.frame(Gene=g,Feature=v,N1=length(x),N0=length(y),
      Difference=mean(x)-mean(y),P=wilcox.test(x,y,alternative="two.sided",exact=FALSE)$p.value)
  }
  for (e in endpoints) {
    b <- transform(d, time=d[[paste0(e,"_days")]], event=d[[e]], value=d[[g]], z=as.numeric(scale(d[[g]])))
    b <- b[complete.cases(b[c("time","event")]),]
    stopifnot(all(is.finite(b$time)), all(b$time>=0))
    cut <- median(b$value)
    b$group <- factor(ifelse(b$value>cut,"High","Low"),levels=c("Low","High"))
    k <- survfit(Surv(time,event) ~ group,data=b)
    saveRDS(k,file.path(a[3],paste0(g,"_",e,"_KM.rds")))
    lr <- survdiff(Surv(time,event) ~ group,data=b)
    km[[length(km)+1]] <- data.frame(Gene=g,Endpoint=e,N=nrow(b),Median=cut,P=pchisq(lr$chisq,1,lower.tail=FALSE))
    b <- b[complete.cases(b[c("Age18","INSS4","MYCN_amp")]),]
    f <- if (e=="EFS") Surv(time,event) ~ z + MYCN_amp + strata(Age18,INSS4) else
                       Surv(time,event) ~ z + INSS4 + strata(Age18,MYCN_amp)
    fits <- list(M1=coxph(Surv(time,event)~z,data=b),M6=coxph(f,data=b))
    for (model in names(fits)) {
      fit <- fits[[model]]
      ph <- cox.zph(fit)$table
      ci <- exp(confint(fit)["z",])
      cox[[length(cox)+1]] <- data.frame(Gene=g,Endpoint=e,Model=model,N=fit$n,Events=fit$nevent,
        HR=exp(coef(fit)[["z"]]),Lower=ci[1],Upper=ci[2],P=summary(fit)$coef["z","Pr(>|z|)"],
        PH_gene=ph["z","p"],PH_global=ph["GLOBAL","p"],row.names=NULL)
    }
    if (a[1]=="Kocak" && g=="USP6NL" && e=="EFS") {
      te <- b$time[b$event==1]
      stopifnot(all(te>0))
      t0 <- median(te)
      null <- coxph(update(f,. ~ . - z),data=b)
      tv <- coxph(update(f,. ~ . + tt(z)),data=b,tt=function(x,t,...) x*log(t/t0))
      lrt <- function(reduced,df) pchisq(2*(tv$loglik[2]-reduced$loglik[2]),df,lower.tail=FALSE)
      overall <- lrt(null,2)
      save_table(data.frame(Reference_days=t0,Interaction_P=lrt(fits$M6,1),Overall_P=overall),"time_tests")
      days <- as.numeric(quantile(te,c(.1,.25,.5,.75,.9)))
      X <- cbind(1,log(days/t0))
      idx <- c("z","tt(z)")
      eta <- drop(X %*% coef(tv)[idx])
      delta <- qnorm(.975)*sqrt(rowSums((X %*% vcov(tv)[idx,idx])*X))
      save_table(data.frame(Days=days,HR=exp(eta),Lower=exp(eta-delta),Upper=exp(eta+delta)),"time_HR")
    }
  }
}
save_table(adjust(do.call(rbind,expr)),"expression")
save_table(adjust(do.call(rbind,km)),"logrank")
models <- do.call(rbind,cox)
models$FDR <- ave(models$P,models$Model,FUN=function(p) p.adjust(p,"BH"))
save_table(models,"cox")
final <- subset(models,Model=="M6",select=c(Gene,Endpoint,Model,N,Events,P))
if (a[1]=="Kocak") {
  i <- final$Gene=="USP6NL" & final$Endpoint=="EFS"
  final$Model[i] <- "Time-varying"
  final$P[i] <- overall
}
save_table(adjust(final),"final_tests")
