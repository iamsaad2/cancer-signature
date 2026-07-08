library(dplyr)

##This file processes the cleaned SEER age-stratified data and produces, for each##
##cancer type, the age-adjusted rate per calendar year (1975-2023) that is used as##
##the input to the Joinpoint Regression Program. Run from the repository root.##

##2000 US standard population weights (Census P25-1130) for the 16 five-year age##
##groups from 5-9 to 80-84, used to age-adjust the annual rates##
std_pop = c(72533, 73032, 72169, 66478, 64529, 71044, 80762, 81851,
	    72118, 62716, 48454, 38793, 34264, 31773, 26999, 17842)
age_start = seq(5, 80, by = 5)

##Cancer types in the order used throughout the analysis##
cancer_list = c("All", "Oropharynx", "Esophagus", "Stomach", "Colorectum", "Liver/bile duct",
		"Liver", "Pancreas", "Lung/bronchus", "Melanoma", "Breast", "Cervix", "Uterus",
		"Ovary", "Prostate", "Testis", "Bladder", "Kidney", "Thyroid", "Hodgkin", "NHL", "Leukemia")

##Age-adjust the annual rate for a single cancer type##
age_adjust <- function(df) {
	out = data.frame()
	for ( yr in sort(unique(df$Year)) ) {
		df_yr = df %>% filter(Year == yr)
		df_yr = df_yr[match(age_start, df_yr$AgeStart), ]
		rate = 100000 * df_yr$Count / df_yr$Population
		adj = sum(std_pop * rate, na.rm = TRUE) / sum(std_pop)
		out = rbind(out, data.frame("Cancer" = 0, "Sex" = 0, "Year" = yr, "Rate" = adj))
	}
	out
}

################################################################################################################
##For incidence rate##
################################################################################################################
inc_files = c("Both" = "overall-incidence-age.csv", "Male" = "male-inc-age.csv", "Female" = "female-age-inc.csv")
for ( sex in names(inc_files) ) {
	data = read.csv(paste("input/age-stratified/", inc_files[sex], sep = ""))
	result = data.frame()
	for ( idx in 1:length(cancer_list) ) {
		df = data %>% filter(Cancer == cancer_list[idx])
		if ( nrow(df) == 0 ) next
		temp = age_adjust(df)
		temp$Cancer = idx - 1
		result = rbind(result, temp)
	}
	write.table(result, paste("input/aapc/Incidence_aapc_", sex, ".txt", sep = ""),
		    col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
	print(paste("Incidence -", sex, "- done", sep = " "))
}

################################################################################################################
##For mortality rate##
################################################################################################################
mort_files = c("Both" = "mortality-overall-age.csv", "Male" = "male-mort-age.csv", "Female" = "female-mort-age.csv")
for ( sex in names(mort_files) ) {
	data = read.csv(paste("input/age-stratified/", mort_files[sex], sep = ""))
	result = data.frame()
	for ( idx in 1:length(cancer_list) ) {
		df = data %>% filter(Cancer == cancer_list[idx])
		if ( nrow(df) == 0 ) next
		temp = age_adjust(df)
		temp$Cancer = idx - 1
		result = rbind(result, temp)
	}
	write.table(result, paste("input/aapc/Mortality_aapc_", sex, ".txt", sep = ""),
		    col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
	print(paste("Mortality -", sex, "- done", sep = " "))
}
