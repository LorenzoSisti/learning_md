---
title: "Molecular Dynamics: Observables"
exports:
   - format: pdf
---

Since, in principle, we have access to the whole phase space, in MD simulations we can compute averages of any (classical) observable. Here I present a short list of some useful (and common) quantities.

:::{note}
It is pointless to try and summarize all the possible observables that we can compute with MD, as they are often system-dependent and hence the list would necessarily be incomplete. I therefore focus on the so-called **stability analysis** that are routinely run after each MD simulation to check the general protein behavior: RMSD, RMSF, gyration radius, secondary structure analysis.
:::

### Radial distribution function

The simplest, and most straightforward, piece of structural information that can be extracted from simulation output is encoded in the pair correlation function, also known as the radial distribution function, $g(r)$.

Let us start by defining a function $n(r)$ such that $n(r)dr$ represents the number of particles found between $r$ and $r+dr$, assuming the origin is placed at a random particle. With this definition, the total number of particles contained within a sphere of radius $R$ centered on a random particle is:

$$
N(R) = \int_0^R n(r)dr.
$$

For an ideal gas, $n(r) = 4\pi r^2 \rho$, where $\rho$ is the number density $(N-1)/V$.

The function $g(r)$ is defined as:

$$
g(r) \equiv \frac{n(r)}{4\pi r^2 \rho},
$$

and it indicates how much denser the system is at a distance $r$ compared to an ideal gas. The function $g(r)$ is always positive and, for large values of $r$, $g(r) \to 1$. The $g(r)$ is a central observable in molecular simulations, as it can be used to estimate many other quantities (see *e.g.* @hansen2013theory).

```{figure} figures/rdf.png
:name: fig:rdf
:align: center
:width: 550px

The radial distribution function of a Lennard-Jones fluid at $k_B T / \epsilon = 0.71$ and $\rho \sigma^3 = 0.844$. Superimposed on the plot is a cartoon that shows the interpretation of the features of the $g(r)$, highlighting the first and second shells around the central particle (coloured in red). Adapted from [Wikipedia](https://en.wikipedia.org/wiki/Radial_distribution_function).
```

[](#fig:rdf) shows a typical shape of $g(r)$, together with a 2D cartoon that gives an idea of how the structural features of the system determine the resulting radial distribution function. Near the origin, $g(r) = 0$ due to the excluded volume. This is always observed in simple liquids and, more generally, in systems with short-range repulsions (such as atom-based systems). For soft (or ultrasoft) potentials, which are typically effective, $g(r)$ may not be zero even at the origin.

[](#fig:rdf) also conveys a second message: the packing of objects with excluded volume inevitably generates oscillations in the $g(r)$ function, with a periodicity determined by the diameter of the particles themselves.

```{figure} figures/rdf_water.png
:name: fig:rdf_water
:align: center
:width: 400px

The (a) $O-O$ and (b) $O-H$ radial distribution functions of SPC/E liquid water at $-10^\circ$ C. Taken from [](doi:10.1063/1.465158
).
```

In a system composed by atoms (or particles) of different types, it is possible to define radial distribution functions between pairs of atom types. For instance, when simulating water it is common to define $g_{OO}(r)$, $g_{HH}(r)$, and $g_{HO}(r)$, which provide information on the oxygen-oxygen, hydrogen-hydrogen and hydrogen-oxygen pair correlations, respectively. See [](#fig:rdf_water) for an example.

### Mean-squared displacement

The mean squared displacement (MSD) quantifies the extent of particle diffusion within a system over time. It provides insights into the mobility of particles by tracking how far each particle moves from its original position. Formally, for a given particle $i$, the MSD at time $t$ is calculated as the average of the squared differences between its position $\vec r_i(t)$ at that time and its initial position $\vec r_i(0)$, represented as $\text{MSD}_i(t) = \langle |\vec r_i(t) - \vec r_i(0)|^2 \rangle$, so that the overall MSD is

$$
\text{MSD}(t) = \frac{1}{N} \sum_{i=1}^N \langle |\vec r_i(t) - \vec r_i(0)|^2 \rangle
$$

In MD simulations, the MSD can be computed by first recording the position of each particle at each timestep, then calculating the squared displacement for each particle relative to its starting position, and finally averaging this value over all particles. If the system is ergodic, as it is often the case, we can also average over different time origins to decrease the statistical error. This is done by averaging contributions of the type $|\vec r_i(t_0 + t) - \vec r_i(t_0)|^2$ for multiple values of $t_0$.

```{figure} figures/msd.png
:name: fig:msd
:align: center
:width: 550px

The mean-squared displacement of a coarse-grained system (a tetravalent [patchy particle](https://en.wikipedia.org/wiki/Patchy_particles) model) computed at fixed density and varying ratio between the attraction strength $\epsilon$ (kept constant) and the thermal energy, $k_B T$. Taken from [](doi:10.1063/5.0209151).
```

The MSD provides essential information on diffusive behavior, as its time dependence can help distinguish between different diffusion regimes, such as ballistic ($\text{MSD}(t) \sim t^2$), brownian ($\text{MSD}(t) \sim t$), or subdiffusive (*e.g.* $\text{MSD}(t) \sim t^\alpha$, with $\alpha$ < 1), which are characteristic of different types of material and dynamical properties. [](#fig:msd) provides an example of a system that, depending on temperature, experience all these regimes.

:::{warning}
In order to correctly compute the MSD in simulations with periodic-boundary conditions, particles have to be allowed to seamlessly move across the box boundaries. However, for highly-diffusing systems, this means that the coordinates of particles can grow to very large values, which would decrease the overall numerical stability, since arithmetic operations are less accurate the larger the operands are. A common solution is to keep the particles in the central box by applying PBC, while at the same time keeping track of the number of times they cross each box boundary.
:::

### Root mean-squared deviation

The root mean-squared deviation (RMSD) is a measure commonly used to assess the structural deviation of a molecule or a set of particles from a reference structure, typically the initial or an experimentally determined structure. It quantifies the average distance between corresponding atoms in two structures, giving insight into conformational changes over time. The RMSD is particularly useful in studying the stability and flexibility of molecular structures, such as proteins, over the course of a simulation.

Formally, for a system with $N$ atoms, the RMSD at time $t$ relative to a reference structure is given by:

$$
\text{RMSD}(t) = \sqrt{\frac{1}{N} \sum_{i=1}^{N} |\vec r_i(t) - \vec r_i^{\text{ref}}|^2}
$$ (eq:rmsd)

where $\vec r_i^{\text{ref}}$ is the position of the $i$-th atom in the reference structure. To compute the RMSD in MD simulations, Eq. [](#eq:rmsd) is evaluated after the configuration at time $t$ is aligned with the reference structure (typically minimizing rotational and translational differences). Formally, this can be written as

$$
\text{RMSD}(t) = \sqrt{\frac{1}{N} \sum_{i=1}^{N} |\hat R \cdot \vec r_i(t) + \vec t - \vec r_i^{\text{ref}}|^2},
$$ (eq:aligned_rmsd)

where $\hat R$ and $\vec t$ are the rotation matrix and translation vector that minimise the resulting RMSD, respectively. The most common use of the RMSD is to plot it as a function of time to analyse the stability of the molecule: lower RMSD values indicate that the structure remains close to the reference, while higher values suggest significant conformational changes. It is rather common to only use a subset of atoms to compute the RMSD (*e.g.* to compare the structure of two polypeptides with different sequences, only backbone atoms are used).

In GROMACS, the RMSD can be computed with the `rms` module:

```bash
gmx rms -s md.tpr -f md_nopbc.xtc -o rmsd.xvg     
```

```{figure} figures/rmsd_amber.png
:name: fig:rmsd_amber
:align: center
:width: 550px

The RMSD of a Alanine dipeptide simulated with [Amber](https://ambermd.org/). Taken from [this Amber tutorial](https://ambermd.org/tutorials/basic/tutorial0/index.php).
```

[](#fig:rmsd_amber) shows the RMSD of a simulation of a small molecule (an Alanine dipeptide). In this example the small value of the RMSD throughout the trajectory shows that there is no significant conformational change in the positions of the atoms relative to the starting structure.

### Root mean-squared fluctuation

The root mean-squared fluctuation (RMSF) is a measure of how much each atom (or residue) of a molecule fluctuates around its average position over the course of a simulation. While the RMSD is a function of time, obtained by averaging over the atoms, the RMSF is a function of the atom index, obtained by averaging over time. It therefore provides a per-atom (or per-residue) picture of the flexibility of a molecule, and is particularly useful to identify the rigid and flexible regions of a protein, such as stable secondary-structure elements, mobile loops or floppy termini.

Formally, for a trajectory made of $T$ frames, the RMSF of the $i$-th atom is given by:

$$
\text{RMSF}_i = \sqrt{\frac{1}{T} \sum_{t=1}^{T} |\vec r_i(t) - \langle \vec r_i \rangle|^2}
$$ (eq:rmsf)

where $\langle \vec r_i \rangle = \frac{1}{T}\sum_{t=1}^{T} \vec r_i(t)$ is the time-averaged position of the $i$-th atom. As for the RMSD, Eq. [](#eq:rmsf) is evaluated after each configuration has been aligned to a reference structure, so that the global rotations and translations of the molecule do not contribute to the fluctuations. Formally, this means replacing $\vec r_i(t)$ with $\hat R(t) \cdot \vec r_i(t) + \vec t(t)$, where $\hat R(t)$ and $\vec t(t)$ are the rotation matrix and translation vector that best superimpose the configuration at time $t$ onto the reference, as in Eq. [](#eq:aligned_rmsd).

The RMSF is usually plotted as a function of the residue number, often using only the C$_\alpha$ atoms or averaging over all the atoms of each residue. Low RMSF values indicate rigid regions, while high values highlight flexible ones: in a folded protein, $\alpha$-helices and $\beta$-sheets typically show small fluctuations, whereas loops and the N- and C-terminal residues fluctuate considerably more. Since the RMSF is a time average, it should only be computed over the equilibrated part of the trajectory, and its values depend on the length of the time window considered: longer windows can capture slower, larger-amplitude motions.

The RMSF is also directly related to the crystallographic B-factors (or temperature factors) reported in PDB files, which measure the thermal fluctuations of atoms in a crystal:

$$
B_i = \frac{8\pi^2}{3}\,\text{RMSF}_i^2.
$$ (eq:bfactor)

This relation makes it possible to compare the flexibility observed in a simulation with experimental data, although crystal packing and static disorder also contribute to the experimental B-factors.

In GROMACS, the RMSF can be computed with the `rmsf` module:

```bash
gmx rmsf -s md.tpr -f md_nopbc.xtc -o rmsf.xvg -res
```

where the `-res` flag averages the fluctuations over the atoms of each residue. Adding `-oq bfactors.pdb` also writes a PDB file in which the B-factor column contains the computed fluctuations, which can be used to colour the structure by flexibility in VMD.

```{figure} figures/rmsf.png
:name: fig:rmsf
:align: center
:width: 550px

The per-residue RMSF of a protein. Termini and loops show larger fluctuations than secondary-structure elements. Credits to [Alessandro Grottesi](https://hpc-forge.cineca.it/files/CoursesDev/public/2017/Scientific_Visualization_for_Computational_Chemistry/Roma/Intro-MD-Simulations.pdf).
```
### Gyration radius

The radius of gyration of a protein is a measure of its compactness. If a protein is stably folded, it will likely maintain a relatively steady value of Rg. If a protein unfolds, its Rg will change over time.

In GROMACS, the gyration radius can be computed with the `gyrate` module:

```bash
gmx gyrate -s md.tpr -f md_nopbc.xtc -o gyrate.xvg
```

```{figure} figures/rg.png
:name: fig:rg
:align: center
:width: 550px

The gyration radius of lysozyme simulated with GROMACS. Taken from [this GROMACS tutorial](www.mdtutorials.com/gmx/lysozyme/).
```

### Secondary structure content

Protein structure is often assessed in terms of secondary structure, that is, the persistence of α-helices, β-sheets, etc. The GROMACS program gmx dssp invokes the Dictionary of Secondary Structure of Proteins (DSSP) algorithm to assign secondary structure to each residue in the protein.

In GROMACS, the secondary structure content can be assessed with the `dssp` module:

```bash
gmx dssp -s md.tpr -f md_nopbc.xtc -tu ns -o dssp.dat -num dssp_num.xvg
```

```{figure} figures/dssp.png
:name: fig:dssp
:align: center
:width: 550px
   
The secondary structure content of lysozyme simulated with GROMACS. Taken from [this GROMACS tutorial](www.mdtutorials.com/gmx/lysozyme/).
```

