args = commandArgs(trailingOnly = TRUE)

##################################################################################
						##Initiation##
##################################################################################
source("functions/apc_func.R")
source("functions/apc_pred.R")
library(segmented)
library(dplyr)

type = args[1]  ##Either Incidence or Mortality##
sex = args[2]   ##Either Both, Male, or Female##
pheno = args[3] ##Cancer index according to the mapping file##

load(paste("input/apc/", type, "_", sex, "/", type, "_", sex, "_", pheno, ".RData", sep = "")) ##input to apc##
output = apc2(input)

n_pred = 5    ##Number of 5-year periods to predict into the future##
n_bs = 1000   ##Number of bootstraps to be performed##

##Define parameters according to input data##
age_range = output$Inputs$D$a
period_range = output$Inputs$D$p
cohort_range = output$Inputs$D$c
interval = age_range[2] - age_range[1]
bs = 0 ##Seed used by apc_pred for the point estimate before bootstrapping##

##################################################################################
				##Prediction according to Rosenberg et al.##
##################################################################################
##We specifically followed the method detailed in Rosenberg et al.##
##(https://pubmed.ncbi.nlm.nih.gov/26063794/)##
m.rose = apc_pred(input, output)
colnames(m.rose)[4] = "rate"

fitted = log(as.vector(output$FittedRates$events/output$FittedRates$offset))
observed = as.vector(input$events/input$offset)
residual = log(observed) - fitted

for ( bs in 1:n_bs ) {
	print(bs)
	set.seed(bs)
	new_data = exp(sample(residual, replace = T) + fitted)
	new_data = matrix(new_data, byrow = F, ncol = length(period_range))
	input$events = input$offset * new_data
	output = apc2(input)

	m_temp = apc_pred(input, output)
	m.rose = cbind(m.rose, m_temp[,4])
	colnames(m.rose)[4+bs] = paste("rate_", bs, sep = "")
}

##################################################################################
			##Forecast future population at risk (Joinpoint)##
##################################################################################
future_period = setdiff(unique(m.rose$Year), period_range)
pop = input$offset

pop_pred <- function(period_range, pop_ss) {
	data = data.frame("period" = period_range, "pop" = pop_ss)
	lm = lm(pop ~ period, data = data)
	out = tryCatch({
			temp = segmented(lm, seg.z = ~period, psi = NA, control = seg.control(n.boot = 50, it.max = 100, fix.npsi = FALSE, seed = 123))
			predict.segmented(temp, data.frame("period" = future_period))
			}, error = function(err) {
			message(" Joinpoint fails and linear regression is used instead.")
			temp = predict.lm(lm, data.frame("period" = future_period))
			return(temp)
			})
	return(out)
}

pop_future = data.frame()
for ( a in 1:length(age_range) ) {
	print(a)
	pop_ss = pop[a, ]
	temp = pop_pred(period_range, pop_ss)
	pop_future = rbind(pop_future, temp)
}
pop = cbind(pop, pop_future)
colnames(pop) = c(period_range, future_period)
rownames(pop) = age_range
pop = pop/100000

##################################################################################
			##Find overall rates across age-group##
##################################################################################
m.rose.all = data.frame()
for ( y in unique(m.rose$Year) ) {
	m_temp = m.rose %>% dplyr::filter(Year == y)
	m_temp = m_temp[order(m_temp$Age), ]
	rownames(m_temp) = m_temp$Age
	m_temp = m_temp %>% select(-c(Year, Cohort, Age))

	##Pooling all age group together##
	m_inc = m_temp * rep(pop[,as.character(y), drop = FALSE], each = ncol(m_temp))
	m_inc = colSums(m_inc)/sum(pop[,as.character(y), drop = FALSE])

	m_inc = as.data.frame(t(as.matrix(m_inc)))
	m_inc = cbind("Year" = y, "Cohort" = "All", "Age" = "All", m_inc)
	m.rose.all = rbind(m.rose.all, m_inc)
	rm(m_temp, m_inc)
}

dir.create(paste("output/", type, "_", sex, sep = ""), showWarnings = FALSE, recursive = TRUE)
save(m.rose, m.rose.all, file = paste("output/", type, "_", sex, "/", type, "_", sex, "_", pheno, "_output.RData", sep = ""))
