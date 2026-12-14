# Run the pinned script in its own environment. Only its two absolute input paths change.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args)==4)
script <- readLines(args[1],warn=FALSE)
inputs <- grep("^(l1stats <- read.delim|mriqc <- read.csv)", script)
stopifnot(length(inputs)==2)
script[inputs] <- c(sprintf('l1stats <- read.delim(%s)', encodeString(args[2],quote='"')),
                    sprintf('mriqc <- read.csv(%s)', encodeString(args[3],quote='"')))
e <- new.env()
eval(parse(text=script),envir=e)
extract <- function(tab,z) {
  data.frame(model=paste0(tab$sequence,"_",tab$confound),
             contrast=z,measure=ifelse(tab$type=="VS","NAcc","BRS"),
             level=ifelse(tab$run=="Session-Level","both_runs","mean_run_icc"),
             adjusted_icc=tab$estimate)
}
write.table(rbind(extract(e$mid_icc_avg,7),extract(e$sr_icc_avg,14)),
            file=file.path(args[4],"original.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
# Independent check of the new nested REML estimator on all three archived contrasts.
d <- merge(e$l1stats,e$mriqc,by=c("sub","ses","run","task"))
d <- subset(d, acq=="multiecho" & confounds=="fmriprep" & space=="mni")
out <- list()
for(z in c(7,11,14)) for(m in c("NAcc","BRS")) {
  tab <- subset(d,zstat==z & task==if(z==7)"mid" else "sharedreward")
  tab$y <- if(m=="NAcc")tab$NAcc_zstat_mean else tab$BRS_corr
  fit <- lme4::lmer(y ~ ses+run+mean_fd+(1|sub)+(1|sub:ses),tab)
  v <- as.data.frame(lme4::VarCorr(fit))
  out[[paste(z,m)]] <- data.frame(contrast=z,measure=m,person_var=v$vcov[v$grp=="sub"],
    visit_var=v$vcov[v$grp=="sub:ses"],residual_var=sigma(fit)^2)
}
write.table(do.call(rbind,out),file=file.path(args[4],"nested-R.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
print(sessionInfo())
