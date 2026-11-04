#Moves files from data subfolder to either raw_data or processed_data subfolder
#Needed when extracting data directly from GEO database to data subfolder.

#Only get files, not subdirectories
files = setdiff(list.files('data/'), 
                list.dirs('data/', recursive = FALSE, full.names = FALSE))

#Place each file in raw data directory or place 10x in correct subdirectory
#for downstream analysis
for(file in files){
  extension = strsplit(file, '[.]')[[1]][2]
  
  if(is.null(extension)){
    
  }
  else if(extension == 'fastq'){
    if(!dir.exists('data/raw_data/')) {
      dir.create('data/raw_data/', recursive = TRUE)
    }
    
    file.rename(paste0('data/', file), paste0('data/raw_data/', file))
  }
  
  else if(extension == 'tsv' || extension == 'mtx'){
    exp = substr(file, 1, 12)
    if(!dir.exists(paste0('data/processed_data/', exp))) {
      dir.create(paste0('data/processed_data/', exp), recursive = TRUE)
    }
    
    file.rename(paste0('data/', file), 
                paste0('data/processed_data/', exp, '/', strsplit(file, '[_]')[[1]][4]))
  }
}

#Remove variables from environment
if(sys.nframe() == 0){
  rm(list = ls())
  gc()
}