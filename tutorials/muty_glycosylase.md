---
title: "Analysing an MD trajectory: MutY with and without DNA"
short_title: Analysing MutY trajectory
exports:
   - format: pdf
---

:::{note}
This tutorial is adapted from the work of Alessio Olivieri, Alessandro Nicola Nardi and Marco D'Abramo (Department of Chemistry, Sapienza University of Rome), published as *Theoretical Insights into MutY Glycosylase DNA Repair Mechanism*, Biochemistry **63**, 1991–1998 (2024), [doi:10.1021/acs.biochem.4c00153](https://doi.org/10.1021/acs.biochem.4c00153). Its structure is based on a Jupyter notebook, to make the tutorial easily readable and modular. Inputs, outputs and the jupyter notebook can be found in the *.zip* folder in the GitHub repository.
:::

```{tip}
One of the best python packages for analysing MD simulations is without doubts - and I would definitely give it a look -  [MDAnalysis](https://www.mdanalysis.org).
```

This example will guide you through the process of analysing a protein MD trajectory in the absence and presence of the protein's physiological ligand, and will hopefully show the power and applications of (even very basic) trajectory processing tools. In addition to the most basic tools, we will see how to apply principal component analysis (PCA) to MD trajectories. 

As MutY is a quite large system, I would not suggest simulating it on your personal laptop unless you want to make it suffer a rather horrible death. For this reason, we will not start this tutorial by simulating the protein. For similar reasons I will not provide the very heavy *.xtc* trajectory files of the simulations, but only the *.mdp* parameters files, and the focus of this tutorial would be on the analysis and interpretation of MD data.

(sec:muty-system)=
## The system

MutY is a DNA glycosylase of the base excision repair (BER) pathway. Its job is to find and repair a specific kind of DNA damage: the mismatch between 8-oxoguanine (OG), the most common product of oxidative damage to guanine, and adenine (A). When MutY finds an OG:A mismatch, it flips the adenine out of the double helix into its catalytic pocket and cuts it off, so that the correct base pair can later be restored.

Here we compare two sets of simulations:

- **free MutY**, the protein alone in water (the *apo* form);
- **MutY(+DNA)**, the protein bound to a DNA double helix containing the lesion.

Comparing the two tells us how binding to DNA changes the structure and the flexibility of the protein.

(sec:muty-requirements)=
## What you need

The analysis runs in Python, in a Jupyter notebook. You will need:

- `numpy` and `matplotlib`, to load and plot the data;
- [`pytraj`](https://amber-md.github.io/pytraj/), the Python interface to AmberTools' `cpptraj`, for the PCA.

All of them can be installed with conda:

```bash
conda install -c conda-forge numpy matplotlib pytraj
```

The RMSD and RMSF data are read from `.xvg` files written by GROMACS. If you start from your own trajectory, you can produce them with the `rms` and `rmsf` modules, for example:

```bash
gmx rms  -s md.tpr -f md_nopbc.xtc -o rmsd.xvg -tu ns
gmx rmsf -s md.tpr -f md_nopbc.xtc -o rmsf.xvg -res
```

Start the notebook by importing the libraries:

```python
import numpy as np
import matplotlib.pyplot as plt
```

(sec:muty-load)=
## Step 1: Load the data

GROMACS `.xvg` files are plain text files with two (or more) columns of numbers, preceded by header lines that start with `@` or `#`. NumPy's `loadtxt` can read them directly, provided we tell it to skip those lines:

```python
rmsd_apo = np.loadtxt('struct_new/rmsd_apo_def.xvg', comments=["@", "%", "#"])
rmsd_sys = np.loadtxt('struct_new/rmsd_sys_def.xvg', comments=["@", "%", "#"])
rmsf_apo = np.loadtxt('struct_new/rmsf_apo_def.xvg', comments=["@", "%", "#"])
rmsf_sys = np.loadtxt('struct_new/rmsf_sys_def.xvg', comments=["@", "%", "#"])
```

Here `apo` refers to free MutY and `sys` to the MutY–DNA complex. Each array has two columns: the first contains time (for the RMSD) or the atom index (for the RMSF), the second the quantity itself. Let's split them into separate arrays:

```python
time = (rmsd_sys[:, 0] / 1000) - 50   # ps -> ns, minus the first 50 ns
index = rmsf_apo[:, 0]

rmsd_apo = rmsd_apo[:, 1]
rmsd_sys = rmsd_sys[:, 1]
rmsf_apo = rmsf_apo[:, 1]
rmsf_sys = rmsf_sys[:, 1]
```

The time is converted from ps to ns, and shifted so that the analysis starts at $t = 0$ after the first 50 ns of the trajectory, which are discarded as equilibration.

(sec:muty-rmsd)=
## Step 2: Structural stability (RMSD)

Let's first look at the RMSD, which measures how far the protein moves away from its reference structure as a function of time. Next to each time series we plot the histogram of its values: if the protein visits more than one conformation, the histogram will show more than one peak.

```python
def plot_rmsd(time, rmsd, color):
    fig = plt.figure()
    gs = fig.add_gridspec(1, 2, width_ratios=(4, 1), wspace=0.05)
    ax = fig.add_subplot(gs[0, 0])
    ax_hist = fig.add_subplot(gs[0, 1], sharey=ax)

    # time series
    ax.plot(time, rmsd, linewidth=0.5, color=color)
    ax.set_xlim([0, 500])
    ax.set_xlabel('Time (ns)', fontsize=14)
    ax.set_ylabel('RMSD (nm)', fontsize=14)
    ax.tick_params(labelsize=14)

    # histogram on the side, sharing the y axis
    ax_hist.hist(rmsd, bins=40, orientation='horizontal', color=color,
                 edgecolor='k', linewidth=0.5)
    ax_hist.tick_params(axis="y", labelleft=False)
    ax_hist.tick_params(axis="x", labelbottom=False, bottom=False)
    return fig

plot_rmsd(time, rmsd_apo, 'paleturquoise').savefig('str_rmsd_apo.png', dpi=300, bbox_inches='tight')
plot_rmsd(time, rmsd_sys, 'orchid').savefig('str_rmsd_sys.png', dpi=300, bbox_inches='tight')
plt.show()
```

:::{figure} figures/muty/rmsd_apo.png
:label: fig:muty-rmsd-apo
:width: 75%

RMSD of free MutY as a function of time (left) and its distribution (right).
:::

:::{figure} figures/muty/rmsd_dna.png
:label: fig:muty-rmsd-dna
:width: 75%

RMSD of MutY bound to DNA as a function of time (left) and its distribution (right).
:::

The two plots behave very differently. For free MutY ([](#fig:muty-rmsd-apo)), the RMSD starts around 0.1 nm, jumps to about 0.2 nm after roughly 65 ns, briefly comes back to lower values around 200 ns, and then fluctuates between 0.15 and 0.25 nm until the end. The histogram has two peaks: the protein visits (at least) two distinct conformations. When MutY is bound to DNA ([](#fig:muty-rmsd-dna)), instead, the RMSD stays around 0.12 nm for the whole simulation, and its histogram has a single peak: the complex remains close to its starting structure.

(sec:muty-rmsf)=
## Step 3: Flexibility (RMSF)

The RMSD tells us *that* the free protein changes conformation, but not *where*. To find out which parts of the protein move, we plot the RMSF of the two systems one above the other:

```python
ticks = [1, 50, 100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600]

ax2 = plt.subplot(211)
ax2.plot(index, rmsf_sys, c='orchid', label="MutY(+DNA)")
ax2.set_xlim([0, 665])
ax2.set_ylim([0, 0.3])
ax2.set_ylabel('RMSF (nm)', fontsize=10)
ax2.set_xticks(ticks, ticks)
ax2.legend(fontsize=8)

ax1 = plt.subplot(212)
ax1.plot(index, rmsf_apo, c='paleturquoise', label="free MutY")
ax1.set_xlim([0, 665])
ax1.set_ylim([0, 0.3])
ax1.set_xlabel('Atom Index', fontsize=10)
ax1.set_ylabel('RMSF (nm)', fontsize=10)
ax1.set_xticks(ticks, ticks)
ax1.legend(fontsize=8)

plt.tight_layout()
plt.savefig('rmsf.png', dpi=300, bbox_inches='tight')
plt.show()
```

Using the same axis limits for both panels makes the comparison immediate.

:::{figure} figures/muty/rmsf_apo_vs_dna.png
:label: fig:muty-rmsf
:width: 80%

RMSF of MutY bound to DNA (top) and of free MutY (bottom).
:::

In both systems the termini fluctuate the most, as is common. Away from them, however, the free protein ([](#fig:muty-rmsf), bottom) shows a broad region of high flexibility between indices 230 and 350, with fluctuations reaching more than 0.2 nm. In the complex (top), the same region fluctuates no more than about 0.1 nm: binding to DNA makes it much more rigid. Other regions, such as the peak around index 470, behave similarly in the two systems.

(sec:muty-pca)=
## Step 4: Principal component analysis

The RMSD and RMSF reduce the motion of thousands of atoms to a single number per frame or per atom. *Principal component analysis* (PCA) takes a different route: it looks for the few collective motions that account for most of the fluctuations of the protein.

Consider the $3N$ Cartesian coordinates $x_i$ of the $N$ atoms we are interested in, after each frame has been aligned to a reference structure. Their covariance matrix is

$$
C_{ij} = \langle (x_i - \langle x_i \rangle)(x_j - \langle x_j \rangle) \rangle,
$$ (eq:muty-covariance)

where $\langle \cdot \rangle$ denotes the average over all frames. Diagonalising $C$ yields $3N$ eigenvectors, the *principal components* (PCs), each describing a collective motion of the atoms, and $3N$ eigenvalues $\lambda_k$, each giving the variance of the motion along the corresponding PC. Ordering the eigenvalues from the largest to the smallest, the first few PCs capture the largest-amplitude motions of the protein, and these are often the ones that are functionally relevant.

Each frame of the trajectory can then be *projected* onto the PCs, giving its coordinates along PC1, PC2, and so on. Plotting a trajectory in the plane of the first two PCs is a simple way to see which conformations it visits and how it moves between them.

We will use `pytraj` to perform the PCA on the backbone atoms of residues 18 to 218:

```python
import pytraj as pt

# load the trajectory (backbone atoms only) and its topology
traj = pt.load('pca/back_all.pdb', 'pca/cryst_back.pdb')

# compute the first 10 principal components
data = pt.pca(traj, mask=':18-218', n_vecs=10)
```

`pt.pca` aligns the frames, builds the covariance matrix of Eq. [](#eq:muty-covariance) and diagonalises it. It returns the projections of the frames onto the PCs (`data[0]`) and the eigenvalues and eigenvectors (`data[1]`).

(sec:muty-pca-eigenvalues)=
### How many components do we need?

To see how much of the total motion each PC describes, we normalise the eigenvalues by their sum:

```python
eigval = data[1][0]
eigval_norm = eigval / np.sum(eigval)
print('eigenvalues normalized \n', eigval_norm)
```

```text
eigenvalues normalized
 [0.60319332 0.10139848 0.08291751 0.05534376 0.04047037 0.02986433
 0.02681029 0.02159927 0.01948488 0.01891778]
```

and plot them together with their cumulative sum:

```python
cum_sum_exp = np.cumsum(eigval_norm)

plt.bar(range(len(eigval_norm)), eigval_norm, align='center', color='plum',
        label='Individual Variance')
plt.step(range(len(cum_sum_exp)), cum_sum_exp, where='mid', color='darkslateblue',
         label='Cumulative Variance')
plt.ylabel('Explained Variance Ratio', fontsize=15)
plt.xlabel('Principal Component Index', fontsize=15)
plt.legend(loc='best')
plt.tight_layout()
plt.savefig('eigval.png', dpi=300)
plt.show()
```

:::{figure} figures/muty/pca_eigenvalues.png
:label: fig:muty-eigenvalues
:width: 70%

Fraction of the total variance explained by each of the first 10 principal components (bars) and their cumulative sum (line).
:::

The first PC alone accounts for 60% of the variance among the first 10 components, while the next two contribute about 10% and 8% ([](#fig:muty-eigenvalues)). The motion of the protein is therefore dominated by a single collective motion. Note that the normalisation is done over the 10 computed eigenvalues, not over all $3N$ of them, so these fractions refer to the first 10 PCs only.

(sec:muty-pca-projection)=
### Projecting the trajectory

Finally, let's project each frame onto the first two PCs, colouring the points by the frame number to follow the evolution in time:

```python
projection_data = data[0]
frames = np.arange(traj.n_frames)

plt.scatter(projection_data[0], projection_data[1], c=frames, cmap='plasma',
            marker='o', alpha=0.5)
plt.xlabel('PC1', fontsize=15)
plt.ylabel('PC2', fontsize=15)
cbar = plt.colorbar()
cbar.set_label('Time (ns)', fontsize=15)
plt.show()
```

:::{figure} figures/muty/pca_projection.png
:label: fig:muty-pca
:width: 70%

Projection of the trajectory onto the first two principal components. The colour of each point indicates the time of the corresponding frame.
:::

The trajectory visits two well-separated groups of conformations along PC1 ([](#fig:muty-pca)): the early frames (dark) cluster around PC1 $\approx -15$, the late frames (yellow) around PC1 $\approx +20$, and only a few frames lie in between. The protein undergoes a large conformational change during the simulation, and PC1 describes it. To see what this motion looks like, the next step would be to visualise the structures at the two extremes of PC1, for example with VMD.

(sec:muty-exercises)=
## Possible variations

:::{exercise}
:label: ex:muty-pca-apo-dna
Perform the PCA separately on the trajectories of free MutY and of the MutY–DNA complex. Compare the eigenvalue spectra: which of the two systems shows larger collective motions?
:::

:::{exercise}
:label: ex:muty-rmsf-region
Identify the residues of the flexible region of free MutY (indices 230–350 in [](#fig:muty-rmsf)). Where are they located with respect to the DNA in the complex?
:::
