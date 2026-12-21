args = base::commandArgs(trailingOnly=TRUE)

library(rgcam)
library(dplyr)

###############################################################################################

# Path to GCAM outputs
db_path<-'../../../../intermediate_model_outputs/1_iam/gcam_output_databases/'

# Path to query XML file
query_file_path<-'../query_files/temperature_queries.xml'

# Path to output results directory
results_path<-'../../../../intermediate_model_outputs/1_iam/gcam_queried_scenarios/'

###############################################################################################

dbs<-c(args[1])

make_query<-function(scenario){
dbLoc<-paste0(db_path,scenario)
dir.create(file.path(results_path,scenario))
queryFile<-paste0(query_file_path)
queryData=paste0(results_path,scenario,"/",'proj.dat')
queryResult<-rgcam::addScenario(dbLoc,queryData,queryFile=queryFile)
file.remove(queryData)
return(queryResult)
}

for (i in 1:length(dbs)) {
	outs <- make_query(dbs[i])
	# get individual queries with outs[[1]][1], outs[[1]][2], etc.
	for (j in 1:length(outs[[1]])) {
		 readr::write_csv(outs[[1]][[j]],paste0(results_path,dbs[i],"/",dbs[i],"_",gsub(" ","_",names(outs[[1]][j])),".csv"))
	}
}
