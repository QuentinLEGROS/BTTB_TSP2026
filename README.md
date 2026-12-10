# Breaking Toeplitz to See Ridges

> [!IMPORTANT]
> **Notice regarding the numerical experiments (December 10, 2026)**
>
> An error has been identified in the numerical experiments associated
> with this paper. Real-valued Gaussian noise was inadvertently added
> to complex-valued synthetic signals, leaving their imaginary parts
> unaffected.
>
> This error significantly affects the reported experimental performance,
> particularly at very low SNRs. The theoretical results concerning
> the BTTB covariance structure and its disruption by deterministic
> signals remain valid.
>
> The affected experiments are currently being reassessed using the
> appropriate noise model. Until corrected results are available,
> the reported experimental performance should be interpreted with caution.
>
> We apologize for this error and thank Dominique Fourer for bringing
> it to our attention.



This repository provides the MATLAB implementation used in the paper:

**Q. Legros and K. A. Meraim.** _Breaking Toeplitz to See Ridges._ Proc. IEEE TSP 2026.

## Overview

This MATLAB code implements methods for generating an auxiliary time-frequency saliency map improving the SNR in the presence of (non necessarily white) strong noise.
It computes the figures used in the paper

## Usage

Call the scriptname corresponding to the figure / table of the paper (eg. Fig1)


## Requirements

- MATLAB 2013 or later
- TFTB  (time-frequency toolbox)

## If you reuse this code in a paper, please cite the article.

## License

© 2026 Quentin Legros. All rights reserved.

This code is released under the MIT License (see `LICENSE`).

Attribution / citation request: If you use this code in academic work, please cite the paper listed above.  
Please also retain the copyright notice and this license text in any redistribution, as required by the MIT License.

For questions, contact: quentin.legros@univ-orleans.fr


## Contact 

quentin.legros@univ-orleans.fr   
