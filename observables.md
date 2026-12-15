---
title: "Molecular Dynamics: Observables"
exports:
   - format: pdf
---

Since, in principle, we have access to the whole phase space, in MD simulations we can compute averages of any (classical) observable. Here I present a short list of some useful (and common) quantities.

(sec:compute_pressure)=
### Pressure

:::{tip}
The main source for this part is @allen2017computer.
:::

In the canonical ensemble, for any observable $A$ and generalised coordinate or momentum $h_k$, integrating by parts (and assuming reasonable boundary conditions) one finds

$$
\begin{aligned}
\left\langle \frac{\partial A}{\partial h_k} \right\rangle &= \frac{1}{Q} \int \frac{\partial A}{\partial h_k} \exp(-\beta H) d\lbrace h_i \rbrace = \frac{1}{Q} \int \beta A \frac{\partial H}{\partial h_k} \exp(-\beta H) d\lbrace h_i \rbrace\\
&= \beta \left\langle A \frac{\partial H}{\partial h_k} \right\rangle,
\end{aligned}
$$

which translates to the following generalised equipartition relation:

$$
\left\langle h_k \frac{\partial H}{\partial h_k} \right\rangle = k_B T.
$$ (eq:generalised_equipartition)

If we plug in a generalised momentum and sum over all momenta, Eq. [](#eq:generalised_equipartition) yields the usual equipartition principle:

$$
\left\langle \sum_{i=1}^N \frac{|\vec{p}_i|^2}{m_i} \right\rangle = 3 N k_B T.
$$

By contrast, if we choose to use Cartesian coordinates as generalised coordinates in Eq. [](#eq:generalised_equipartition) and recall that the derivative of the Hamiltonian with respect to a particle coordinate is minus the total force acting on the particle along that coordinate, we find

$$
\left\langle \sum_{i=1}^N \vec{r}_i \cdot \vec{F}_i^{\rm tot} \right\rangle = -3 N k_B T,
$$

where $\vec{r}_i$ is the position of particle $i$. Note that here $\vec{F}_i^{\rm tot}$ is the sum of inter-molecular interactions, $\vec{F}_i^{\rm int}$, and external forces, $\vec{F}_i^{\rm ext}$. If the latter consist only of the forces exerted by the container walls (which keeps the system in a volume $V$ under a pressure $P$), we have

$$
\frac{1}{3} \left\langle \sum_{i=1}^N \vec{r}_i \cdot \vec{F}_i^{\rm ext} \right\rangle = -PV.
$$

Since $\vec{F}_i^{\rm tot} = \vec{F}_i^{\rm int} + \vec{F}_i^{\rm ext}$, we find

$$
P = \frac{N k_B T}{V} + \frac{1}{3V} \left\langle \sum_{i=1}^N \vec{F}_i^{\rm int} \cdot \vec{r}_i \right\rangle \equiv \langle P_{\rm inst} \rangle,
$$ (eq:pressure)

where I have defined the instantaneous pressure $P_{\rm inst}$. The second term in Eq. [](#eq:pressure) represents the contribution from interparticle forces, where $\vec{F}_i^{\rm int}$ is the force on particle $i$ due to all other particles. Applying Eq. [](#eq:pressure) makes it possible to evaluate the pressure in computer simulations.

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

```{figure} figures/rmsd_amber.png
:name: fig:rmsd_amber
:align: center
:width: 550px

The RMSD of a Alanine dipeptide simulated with [Amber](https://ambermd.org/). Taken from [this Amber tutorial](https://ambermd.org/tutorials/basic/tutorial0/index.php).
```

[](#fig:rmsd_amber) shows the RMSD of a simulation of a small molecule (an Alanine dipeptide). In this example the small value of the RMSD throughout the trajectory shows that there is no significant conformational change in the positions of the atoms relative to the starting structure.
