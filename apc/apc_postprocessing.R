library(dplyr)

##This file processes the output from apc_forecast.R and gives the result with cancer##
##incidence/mortality rates and corresponding confidence intervals. Confidence##
##intervals for the forecast periods are percentile intervals from the 1000##
##bootstrap samples. Run from the repository root.##

type = "Incidence"  ##Either Incidence or Mortality##
sex = "Both"        ##Either Both, Male, or Female##

map = read.table(paste("input/apc/", type, "_", sex, "_map.txt", sep = ""), header = TRUE, sep = "\t")

for ( pheno in map$Index ) {

	load(paste("output/", type, "_", sex, "/", type, "_", sex, "_", pheno, "_output.RData", sep = ""))

	##Create desired output table##
	m.rose.total = rbind(m.rose, m.rose.all)
	m.rose.total$Age = as.character(m.rose.total$Age)

	result = data.frame()
	for ( n in 1:nrow(m.rose.total) ) {
		print(n)
		if ( m.rose.total$Year[n] > 2019 ) {
			##Calculate confidence interval via percentile interval (1000 bootstraps)##
			m.rose.sort = sort(m.rose.total[n, 5:ncol(m.rose.total)])
			result_temp = as.data.frame(cbind("Period" = m.rose.total[n,1], "Cohort" = m.rose.total[n,2], "Age" = m.rose.total[n,3],
					    "Rate" = m.rose.total[n,4],
					    "Rate_lower" = m.rose.sort[0.025*(ncol(m.rose.total) - 4)],
					    "Rate_upper" = m.rose.sort[0.975*(ncol(m.rose.total) - 4)]))
		} else {
			result_temp = as.data.frame(cbind("Period" = m.rose.total[n,1], "Cohort" = m.rose.total[n,2], "Age" = m.rose.total[n,3],
					    "Rate" = m.rose.total[n,4], "Rate_lower" = NA, "Rate_upper" = NA), stringsAsFactors = FALSE)
		}
		colnames(result_temp) = c("Period", "Cohort", "Age", "Rate", "Rate_lower", "Rate_upper")
		result = rbind(result, result_temp)
	}

	result$Period = as.numeric(as.character(result$Period))
	result$Age = factor(result$Age, levels = c("7.5", "12.5", "17.5", "22.5", "27.5", "32.5", "37.5", "42.5",
						   "47.5", "52.5", "57.5", "62.5", "67.5", "72.5", "77.5", "82.5", "All"))
	result = result[order(result$Period, result$Age), ]

	write.table(result, paste("output/", type, "_", sex, "/", type, "_", sex, "_", pheno, "_output.txt", sep = ""),
		    col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
}
