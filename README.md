# Co-production

[![Paper](https://img.shields.io/badge/Frontiers_in_Bioengineering_and_Biotechnology-10.3389%2Ffbioe.2021.779405-2ea44f)](https://doi.org/10.3389/fbioe.2021.779405) [![Project page](https://img.shields.io/badge/Project_page-ramanlab.github.io-ee2128)](https://ramanlab.github.io/software/co-fseof/) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
Algorithm to study co-production of multiple metabolites

Analysis 1:
Choose a metabolic model and study all pairs of metabolites that can be co-produced/co-optimized with single intervention (amplification/deletion) in the model.
The intervention strategies along with appropriate scores can be found in the output multiFseofScoreTable

Analysis 2:
Choose a specific set of metabolites and identify higher order interventions of size upto three.
The intervention strategies along with appropriate scores can be found in the output TargetsScoreTable

Coproduction_masterScript.m is the main code for studying co-production. It has files for both all metabolites and higher-order interventions for single set of metabolites.
Organisms studied in master script: Ecoli (iML15151.xml) and yeast (iMM904.xml)

Scripts common to both analysis: FSEOF.m

Scripts for co-production of all pairs of metabolites in a model: 
FSEOFall.m; coFSEOF.m; testresultsFVA.m

Scripts for co-production of specific set of metabolites in a model: 
coFSEOFTargets.m; testresultsFVATargets.m; testresultsFVAMixedTargets.m

All the analysis were performed on MATLAB R2018a and COBRAToolbox v.3.0 and IBM Cplex 12.8 solver.

## Citation

If you use co-FSEOF in your work, please cite:

> Lavanya Raajaraam, Karthik Raman (2022). A computational framework to identify metabolic engineering strategies for the co-production of metabolites. *Frontiers in Bioengineering and Biotechnology* **9**:779405. [doi:10.3389/fbioe.2021.779405](https://doi.org/10.3389/fbioe.2021.779405)

```bibtex
@article{Raajaraam2022A,
  author  = {Lavanya Raajaraam and Karthik Raman},
  title   = {A computational framework to identify metabolic engineering strategies for the co-production of metabolites},
  journal = {Frontiers in Bioengineering and Biotechnology},
  year    = {2022},
  volume  = {9},
  pages   = {779405},
  doi     = {10.3389/fbioe.2021.779405}
}
```

## Learn more

- **Project page:** [ramanlab.github.io/software/co-fseof](https://ramanlab.github.io/software/co-fseof/): an overview, how others have used it, and related publications
- **Blog: It takes two to tango:** https://rbcdsai.iitm.ac.in/blogs/it-takes-two-to-tango-making-bio-production-more-economical/
- **Lab:** [Computational Systems Biology Lab, IIT Madras](https://ramanlab.github.io/)

## License

Released under the [MIT License](LICENSE).
