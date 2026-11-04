#Runs all script sequentially

suppressWarnings(library(tictoc))

#Get scripts only, not subdirectories
scripts = setdiff(list.files('scripts/'), 
                  list.dirs('scripts/', recursive = FALSE, full.names = FALSE))

#Loop through each script and report runtime after completion
for(script in scripts){
  print(paste0('Running ', script))
  tic()
  source(paste0('scripts/', script))
  finish = toc(quiet = TRUE)
  time = finish$toc - finish$tic
  print(paste0(script, ' finished in ', time%/%3600, 'H ', time%/%60, 'M ', round(time%%60, 0), 'S.'))
}

#Remove variables from environment
rm(list = ls())
gc()