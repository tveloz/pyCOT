# Reaction networks (pyCOT text format)

* `biomodels_all/`: SBML files of curated BioModels entries (https://www.ebi.ac.uk/biomodels/), downloaded in 2023.
* `biomodels_all_txt/`: their conversion to pyCOT text format, by
  `projects/COT_Fundamental_Generators_Exploration/data_tools/biomodels_sbml_to_txt.py`
  (`--check` reconverts every SBML file and compares it with these files).
* `BioMD_*/`: copies of the files of `biomodels_all_txt/`, grouped by subject
  (`projects/Generative_Structure_Orgs/scripts/classify_biomd_models.py`, BioModels GO annotations).
* `BiGG/`: BiGG Models genome-scale reconstructions (http://bigg.ucsd.edu, API v2, downloaded in August 2026),
  converted by `projects/Generative_Structure_Orgs/scripts/bigg_to_pycot.py`.
* `biomodels_interesting/`: individual networks used as examples and in the genome-scale corpus
  (see the data section of `projects/COT_Fundamental_Generators_Exploration/README.md`).

The `.pkl` files are caches of earlier analyses and are not needed by the code of
`projects/COT_Fundamental_Generators_Exploration/`.
