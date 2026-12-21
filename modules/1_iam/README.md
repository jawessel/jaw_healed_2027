Steps:



\-install specific GCAM version used (following build\_gcam87 and gcam87\_datasytem instruction files):



&#x09;the specific version of GCAM used in this study is available at: https://github.com/JGCRI/gcam-core/tree/f4b040f207eb2576e2f70f1d8bf0d91abc82ac95



&#x09;this corresponds to version 8.7 with commit f4b040f as the most recent commit before building the model on March 5, 2026.



&#x09;the latest release version corresponding to this build is GCAM8.2. However, certain updates occurred in between the release version and the version built, such as updated CCS emission factors, that should be noted for reproducibility.



\-run addon scripts using R (first run CCS\_global\_policy.R, then run create\_xml.R)



\-place config\_files/ folder within gcam-core/exe and addon/ folder within gcam-core/input



\-place the contents of run\_scripts/ into gcam-core/exe



\-within config files, adjust xmldb-location to save outputs elsewhere



\-database outputs and queried outputs are located in intermediate\_model\_outputs as they are larger files



\-trajectories.csv is created using the queried outputs for scenarios

