# paramounter: Measure LC-MS Processing Parameters Directly from Your Data

Measures universal liquid chromatography-mass spectrometry parameters -
mass tolerance, noise level, peak width, signal-to-noise ratio, peak
height, and instrument mass and retention time shift - directly from
centroided data files, then translates them into processing settings for
'xcms', MS-DIAL, and MZmine. Unlike approaches that search a parameter
space against an objective function, the parameters are measured from
the data itself, so a single pass over the files is enough. Implements
the method of Guo and Huan (2022)
[doi:10.1021/acs.analchem.1c04758](https://doi.org/10.1021/acs.analchem.1c04758)
.

## See also

Useful links:

- <https://github.com/wmoldham/paramounter>

- <https://wmoldham.github.io/paramounter/>

- Report bugs at <https://github.com/wmoldham/paramounter/issues>

## Author

**Maintainer**: William Oldham <wm.oldham@gmail.com>
([ORCID](https://orcid.org/0000-0003-3029-4866)) \[copyright holder\]

Authors:

- William Oldham <wm.oldham@gmail.com>
  ([ORCID](https://orcid.org/0000-0003-3029-4866)) \[copyright holder\]

Other contributors:

- HuanLab (original Paramounter code and the demo data in inst/extdata;
  see inst/COPYRIGHTS) \[copyright holder\]
