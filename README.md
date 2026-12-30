# Modeling and Beamforming Optimization for Pinching-Antenna Systems

The code for the paper

**Z. Wang, C. Ouyang, X. Mu, Y. Liu, and Z. Ding, “Modeling and Beamforming Optimization for Pinching-Antenna Systems,” *IEEE Transactions on Communications*, vol. 73, no. 12, pp. 13904–13919, Dec. 2025.** [[IEEE](https://ieeexplore.ieee.org/document/11202577)] [[arXiv](https://arxiv.org/abs/2502.05917)]

<p align="center">
  <img src="figures/Fig_1.png" width="800" alt="A conventional base station faces blockage and high path loss, while pinching antennas on a waveguide serve nearby users with unobstructed links.">
  <br>
  <em>Fig. 1. Conventional wireless system (left) and pinching-antenna system (right).</em>
</p>

## Running the simulations

### Prerequisites

- [MATLAB](https://www.mathworks.com/products/matlab.html) R2016b or later

### Launch

Open the repository root in MATLAB.

Run `main.m` for the proposed beamforming algorithms.

Run `Fig_6.m` through `Fig_12.m` individually for the corresponding figures in the paper. Each script saves its outputs in `results/`.

### Simulation settings

The simulations use random samples, so numerical results may differ from those in the paper. Figs. 7–12 are averaged over 100 samples by default.

The number of samples, random seed, and minimum user separation can be configured in [para_init.m](functions/para_init.m). A minimum separation of 5 m along the y-axis is imposed by default to avoid simultaneously scheduling users with highly correlated channels.

## Citing

If you use this code in your research, please cite our paper.

```bibtex
@article{wang2025modeling,
  title={Modeling and Beamforming Optimization for Pinching-Antenna Systems},
  author={Wang, Zhaolin and Ouyang, Chongjun and Mu, Xidong and Liu, Yuanwei and Ding, Zhiguo},
  journal={{IEEE} Trans. Commun.},
  volume={73},
  number={12},
  pages={13904--13919},
  month=dec,
  year={2025},
  doi={10.1109/TCOMM.2025.3621049}
}
```
