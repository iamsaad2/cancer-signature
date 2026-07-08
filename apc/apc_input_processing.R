library(dplyr)

##This file reorganizes the cleaned SEER age-stratified data into the input format##
##required by the age-period-cohort functions (functions/apc_func.R). Counts are used##
##as events and population as offset, aggregated into 5-year age groups and 5-year##
##calendar periods. One .RData file is written per cancer type. Run from the##
##repository root.##

first_year = 1975
n_period = 9    ##Nine complete 5-year periods covering 1975-2019##
interval = 5

cancer_list = c("All", "Oropharynx", "Esophagus", "Stomach", "Colorectum", "Liver/bile duct",
		"Liver", "Pancreas", "Lung/bronchus", "Melanoma", "Breast", "Cervix", "Uterus",
		"Ovary", "Prostate", "Testis", "Bladder", "Kidney", "Thyroid", "Hodgkin", "NHL", "Leukemia")

##Cleaned SEER files, one per measure and sex##
file_list = list(c("Incidence", "Both",   "overall-incidence-age.csv"),
		 c("Incidence", "Male",   "male-inc-age.csv"),
		 c("Incidence", "Female", "female-age-inc.csv"),
		 c("Mortality", "Both",   "mortality-overall-age.csv"),
		 c("Mortality", "Male",   "male-mort-age.csv"),
		 c("Mortality", "Female", "female-mort-age.csv"))

for ( f in file_list ) {
	type = f[1]
	sex = f[2]
	data = read.csv(paste("input/age-stratified/", f[3], sep = ""))
	dir.create(paste("input/apc/", type, "_", sex, sep = ""), showWarnings = FALSE, recursive = TRUE)
	map = data.frame()

	for ( idx in 1:length(cancer_list) ) {
		cancer = cancer_list[idx]
		df = data %>% filter(Cancer == cancer, Year < first_year + interval*n_period)
		if ( nrow(df) == 0 ) next

		##Assign a 5-year period and a 5-year age group to every row##
		df$period = (df$Year - first_year) %/% interval
		df$agegrp = (df$AgeStart - 5) %/% interval
		age_list = sort(unique(df$agegrp))

		##Fill the events (counts) and offset (population) matrices [age x period]##
		events = matrix(0, length(age_list), n_period)
		offset = matrix(0, length(age_list), n_period)
		for ( i in 1:nrow(df) ) {
			r = match(df$agegrp[i], age_list)
			c = df$period[i] + 1
			events[r, c] = events[r, c] + df$Count[i]
			offset[r, c] = offset[r, c] + df$Population[i]
		}

		##Assemble the input list expected by apc2()##
		input = list()
		input$name = paste("US", cancer, type, "rate", sep = " ")
		input$description = cancer
		input$events = events
		input$offset = offset
		input$a = seq(5 + interval*min(age_list), 5 + interval*(max(age_list) + 1), by = interval)
		input$p = seq(first_year, first_year + interval*n_period, by = interval)

		save(input, file = paste("input/apc/", type, "_", sex, "/", type, "_", sex, "_", idx, ".RData", sep = ""))
		map = rbind(map, data.frame("Index" = idx, "Cancer" = cancer))
		print(paste(type, sex, cancer, "-Success with", nrow(events), "age groups", sep = " "))
	}

	write.table(map, paste("input/apc/", type, "_", sex, "_map.txt", sep = ""),
		    col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)
}
