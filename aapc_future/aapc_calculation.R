args = commandArgs(trailingOnly = TRUE)

#####################################################################################################################################################################
aapc_calc <- function(seg) {
	if ( length(seg$coefficients) > 2 ) {
		out = 100*aapc(seg, exp.it = TRUE)[1]
	} else {
		out = 100*(exp(seg$coefficients[2]) - 1)
	}
	out
}
#####################################################################################################################################################################

##This file calculates AAPC using the output from apc_forecast.R. We utilize the##
##segmented package to calculate AAPC as the Joinpoint Regression Program is not##
##executable on the Linux platform (unable to perform parallel computing). The AAPC##
##is calculated over the forecast period; its confidence interval is the estimate##
##plus/minus 1.96 times the bootstrap standard deviation. Run from the repository root.##

library(dplyr)
library(segmented)

type = args[1]  ##Either Incidence or Mortality##
sex = args[2]   ##Either Both, Male, or Female##
pheno = args[3] ##Cancer index according to the mapping file##

load(paste("output/", type, "_", sex, "/", type, "_", sex, "_", pheno, "_output.RData", sep = ""))
m.rose.total = rbind(m.rose, m.rose.all)

##Restrict to the forecast period and centre the year variable##
m.rose.total = m.rose.total[as.numeric(as.character(m.rose.total$Year)) > 2019, ]
m.rose.total[,1] = as.numeric(as.character(m.rose.total[,1])) - 1977.5

rose_output = data.frame()
for ( a in as.character(unique(m.rose.total$Age)) ) {
	print(a)
	m.rose.all = m.rose.total %>% filter(Age == a)

	##Calculate AAPC from actual estimate##
	lm.rose = lm(log(rate) ~ Year, data = m.rose.all)
	my.rose.seg = tryCatch({
			segmented(lm.rose, seg.z = ~Year, psi = NA, control = seg.control(n.boot = 50, it.max = 100, fix.npsi = FALSE))
			}, error = function(err) {
			message(" Joinpoint fails and linear regression is used instead.")
			return(lm.rose)
			})
	aapc.rose.est = aapc_calc(my.rose.seg)

	##Calculate AAPC from bootstrap results##
	aapc.rose.dist = c()
	for ( i in 5:ncol(m.rose.all) ) {
		m.rose.ss = m.rose.all[, c(1,i)]
		colnames(m.rose.ss)[2] = "rate"
		lm.rose.ss = lm(log(rate) ~ Year, data = m.rose.ss)
		my.rose.seg.ss = tryCatch({
				segmented(lm.rose.ss, seg.z = ~Year, psi = NA, control = seg.control(n.boot = 50, it.max = 100, fix.npsi = FALSE))
				}, error = function(err) {
				message(" Joinpoint fails and linear regression is used instead.")
				return(lm.rose.ss)
				})
		aapc.rose.est.ss = aapc_calc(my.rose.seg.ss)
		aapc.rose.dist = c(aapc.rose.dist, aapc.rose.est.ss)
		rm(m.rose.ss, lm.rose.ss, my.rose.seg.ss)
	}
	aapc.rose.dist = sort(aapc.rose.dist)

	rose_temp = data.frame("idx" = pheno, "Age" = a, "est" = aapc.rose.est,
			"lower" = aapc.rose.est - (1.96*sd(aapc.rose.dist)),
			"upper" = aapc.rose.est + (1.96*sd(aapc.rose.dist)))
	rose_output = rbind(rose_output, rose_temp)
}

dir.create(paste("output/AAPC_", type, "_", sex, sep = ""), showWarnings = FALSE, recursive = TRUE)
write.table(rose_output, paste("output/AAPC_", type, "_", sex, "/AAPC_", type, "_", sex, "_", pheno, "_output.txt", sep = ""),
	    col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
