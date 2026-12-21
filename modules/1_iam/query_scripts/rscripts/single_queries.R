library(rgcam)
library(dplyr)

###############################################################################################

# Path to GCAM outputs
db_path<-'/scratch/gpfs/WEIPENG/Jacob_Wessel/GCAM_output/queried_runs/'

# Path to query XML file
query_file_path<-'../query_files/nonCO2_emissions_subsector.xml'

# Path to output results directory
results_path<-'../outputs/'

###############################################################################################

dbpath<-paste0(db_path)
dbs_unfiltered<-list.dirs(dbpath, recursive=FALSE)
dbs1<-basename(dbs_unfiltered)

dbs<-c(dbs1)

make_query<-function(scenario){
dbLoc<-paste0(db_path,scenario)
#dir.create(file.path(results_path,scenario))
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
