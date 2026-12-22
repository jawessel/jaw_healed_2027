Modeling workflow with input data, results, and code for running modeling workflow, processing model outputs, and generating figures for Wessel, Guo, Keller, Shiwang, Srikrishnan, and Peng. "Substituting solar geoengineering for emission reduction increases human mortality through higher air pollution".



Fully reproducing the workflow requires also downloading the "Intermediate model outputs" Zenodo repository that accompanies the same publication.



# Directory structure



## Root level files

* environment\_stitch.yml: used to reproduce the conda environment for python code
* environment\_r\_dnscl.yml: used to reproduce the conda environment for R code on compute cluster, except for querying GCAM
* renv.lock: lockfile for the R environment used on desktop computer, for use with jaw\_healed\_2027.Rproj file

See README files in each directory for more detailed instructions on setting up and running the modeling workflow

In general, any compressed zip files should be opened up prior to running code.



## modules



### 1\_iam

* code related to running GCAM, the global detailed-process integrated assessment model utilized in this study. Including:

  * specific addon files for custom scenarios
  * scenario configuration files
  * scripts to query the resulting databases

### 2\_climate

* code and input data related to earth system model emulation, spatiotemporal downscaling, bias correction, spatial aggregation, etc.

  * 1\_stitches (stitches python package)
  * 2\_bias\_correction (basd python package)
  * 3\_spatial\_aggregation (aligning gridded data with impact regions)

### 3\_air\_quality

* code related to running global InMAP (preparing GCAM outputs, aggregation/downscaling, end-of-pipe scenario, etc.)

  * 0\_GCAM\_to\_IAMC\_Aggregation
  * 1\_GAINS\_mtfr
  * 2\_emissions\_downscaling
  * 3\_global\_InMAP
  * 4\_bias\_correction

### 4\_health\_impacts

* code related to the parallel health impacts assessments for temperature- and pm2.5-attributable mortality

  * pm25\_mortality

    * data\_inputs
    * scripts
    * outputs

      * gridded\_aq\_mort (core results)
      * pm2p5 (population-weighted pm2.5 concentrations)
    * alt\_methods (sensitivities for SI)
  * temperature\_mortality

    * data\_inputs
    * scripts
    * outputs

      * IR\_mortrate (core results)
      * IR\_mortrate\_redvln (reduced population vulnerability results)
      * calculated\_MMTs (minimum mortality temperatures computed)
      * 2100\_monte\_carlo (uncertainty ranges for 2100)
    * alt\_methods (sensitivities for SI)

## intermediate\_model\_outputs

* output data from intermediate steps in the workflow, including very large files, separated for convenience
* this is downloaded separately if needed and placed in the main root directory

  * 1\_iam
  * 2\_climate
  * 3\_air\_quality

## data\_processing\_figure\_generation

* scripts for processing data and producing figures, processed output data, figures

