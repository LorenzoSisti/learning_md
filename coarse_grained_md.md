---
title: "Advanced Molecular Dynamics: Coarse Graining"
exports:
   - format: pdf
---

```{tip}
Much of the material discussed here has been adapted (or plainly taken) from [](doi:10.1063/1.4818908) and [](doi:10.1021/acs.jpcb.2c08731).
```

The time step in all-atom simulations is usually of the order of the femtosecond ($10^{-15}$ s). This means that a simulation running for $10^9$ steps (which is already rather long) would make it possible to explore the dynamics of a system for timescales of the order of microseconds. With dedicated state-of-the-art hardware and very long simulations, small systems can be simulated for milliseconds, but going beyond that is prohibitive. What do we do if we want to explore phenomena with characteristic times that are significantly longer than these values? In this part[^next_part] I will introduce some of the (countless) techniques that have been developed to answer this question.

The idea behind coarse-graining is to simplify complex systems by reducing the level of detail while retaining the physical and chemical properties of interest. There are both practical and conceptual advantages of CG models.

From the practical standpoint, by grouping atoms or molecules into larger units, coarse-graining enables the study of systems that would otherwise be computationally intractable at full atomistic resolution. The speed-up of CG models is due to several contributions:

* The reduction of the number of degrees of freedom (*e.g.* $n$ atoms become $N$ CG sites, with $n > N$).
* The smoothing of the potential energy function, which stems from the space averaging that is inherent to CG procedures and makes it possible to use (often much) larger time steps.
* The forms of the interactions used in CG models, which are often simpler (*e.g.* no long-range interactions).
* Implicit-solvent CG models have much less friction, leading to faster diffusion, and therefore a much more efficient sampling.

On a more conceptual level, reducing the number of degrees of freedom of a system can teach us something about the system itself. Indeed, CG models containing minimal sets of ingredients can be used to understand what are the ingredients underlying the phenomena of interest ([](doi:10.1021/acs.jpcb.2c08731)), which in many-body systems are often emergent properties, as famously discussed in the "More is different" paper by P. W. Anderson ([](doi:10.1126/science.177.4047.393)).

```{figure} figures/CG_cartoon.png
:name: fig:CG_cartoon
:align: center
:width: 600px

Models (here of DNA) with different levels of detail can be used to explore phenomena at different time and length scales. Taken from [](doi:10.1016/j.sbi.2015.11.011).
```

As an example, [](#fig:CG_cartoon) shows some DNA models at different resolution, and the time and length scales that they can access in computer simulations.

A variety of approaches exist for creating coarse-grained models, which are often broadly categorised as either "top-down" or "bottom-up". While the distinction between them is intuitive, many modern models blur these lines by integrating aspects of both philosophies.

A "bottom-up" CG model builds on a detailed, fine-grained (FG) model, which are often classical atomistic models rather than first principles. These models rely on statistical mechanics to reproduce thermodynamic and structural properties of the fine-grained system, using the many-body potential of mean force (see below for a more thorough discussion). While exact applications of this framework are, to date, impractical, all bottom-up models are nevertheless identified by the fact that they are derived from more detailed models.

Conversely, "top-down" models are based on experimental observations of phenomena at scales accessible to the CG model. These models are either generic, focusing on universal principles (*e.g.* scaling behaviour of polymers), or chemically specific, addressing particular systems. While they provide insights into emergent phenomena and large-scale behaviors, making it possible to trace their origin back to basic physical principles, they are not directly tied to more detailed models. As such, validating their assumptions or systematically improving them can be challenging. Unlike bottom-up models, which are constrained by detailed information, top-down models are often under-constrained by experimental data.

In the next sections I will introduce these two classes of models. I will use lowercase letters to refer to FG quantities (*e.g.* $\vec{r}_i$ for the position of atom $i$), and uppercase letters to refer to CG quantities (*e.g.* $\vec{R}_J$ for the position of CG bead $J$). The number of FG atoms and CG beads is $n$ and $N$, respectively.

[^next_part]: In some sense, also the next part will be dedicated to answering this question, but from another point of view.

# Bottom-up models

Bottom-up coarse-grained (CG) models are constructed by systematically deriving interaction potentials from more detailed models, such as atomistic simulations, using principles of statistical mechanics. In these approaches, there is a systematic reduction of the degrees of freedom of the FG description that can be formally described by a (usually linear) mapping operator 

$$
\vec R_I = \vec M_I(\{ \vec r_j \}) = \sum_{i \in I} c_{Ii} \vec r_i.
$$ (eq:CG_mapping)

An example would be describing each group of atoms with their centre of mass, in which case $c_{Ii} \propto m_i$. Note that it is also possible to define mappings where some FG degrees of freedom are not used to define any CG variable (*i.e.* there are some atoms whose position is never used to compute any of the $\{ \vec R_I \}$). A classic example is provided by implicit-solvent models, where the CG variables are defined by the solute's degrees of freedom only, and their interaction contains the effect of the solvent in an *effective* way. With Eq. [](#eq:CG_mapping), it is possible to map each FG configuration into a CG one, so that the overall FG equilibrium distribution $p_r(\{\vec r_j\})$ turns into a "mapped distribution" $P_R(\{ \vec R_J \})$ given by

$$
P_R(\{ \vec R_J \}) = \int d\{\vec r_j\} p_r(\{\vec r_j\}) \prod_I \delta(\vec M_I(\{ \vec r_j \}) - \vec R_I),
$$ (eq:CG_P)

where the integration over the microscopic degrees of freedom is made explicit.

:::{warning} TODO
Add a figure to show the idea behind Eq. [](#eq:CG_P) (*e.g.* that there are $M$ FG configurations that map to the same CG configuration, which therefore has a statistical weight that is given by the sum of the FG statistical weights).
:::

Once the mapping has been chosen (traditionally by intuition, but there are modern machine-learning approaches that try to automatise or assist this choice), the formal interaction between the new (CG) degrees of freedom is the many-body potential of mean force (PMF), also known as effective interaction, which can be formally written as

$$
V_\text{CG}(\{ \vec R_J \}) = -k_B T \log \left( \int d\{\vec r_j\} \exp(-\beta H_{FG}(\{\vec r_j\})) \prod_I \delta(\vec M_I(\{ \vec r_j \}) - \vec R_I) \right) + C,
$$ (eq:CG_H)

where $C$ is a constant. In principle, if the exact form of the CG potential is known at a given state point, then $NVT$ simulations using $V_\text{CG}$ will reproduce the mapped distribution, Eq. [](#eq:CG_P), at that state point. Unfortunately, most of the times evaluating Eq. [](#eq:CG_H) analytically is not possible. There is a rather famous exception that I will mention, since some of you may be already familiar with it.

```{figure} figures/depletion.png
:name: fig:depletion
:align: center

A mixture of large and small particles in a box. The left and right figures show the same configuration in the FG and CG descriptions, respectively. In the left panels, the dashed lines show the regions around large particles where small particles cannot enter. The bottom-left panel shows that, if the two large particles are close enough, their excluded regions overlap, giving raise to an effective interaction due to the larger volume accessible to the small particles.
```

The depletion interaction, which is ubiquitous in soft and biological matter (see *e.g.* [](doi:10.1063/5.0085965)), arises when large and small particles are mixed together. As schematically shown in [](#fig:depletion), the effect is due to the larger volume that is accessible to the small particles if large particles get sufficiently close to each other. Using a simplified model, known as the Asakura-Oosawa (AO) model (see *e.g.* [](doi:10.1063/5.0049350)), it is possible to directly apply Eq. [](#eq:CG_H) to derive the PMF. 

In the AO model, large-large and small-large particles interact through excluded-volume repulsions, while small-small interactions are neglected. If we now define the CG variables as the positions of the large particles, the integration of Eq. [](#eq:CG_H) for the case of **two** large particles immersed in a "sea" of small particles having activity $z$ can be carried out exactly, yielding[^FS_depletion]

$$
V_\text{CG}(R) = 
\begin{cases}
\infty & \text{for } R < \sigma\\
-k_B T z \sigma^3 \frac{\pi (1 + q)^3}{6} \left[ 1 - \frac{3R}{2(1 + q)\sigma} + \frac{R^3}{2(1 + q)^3\sigma^3} \right] & \text{for } \sigma < R < (1 + q)\sigma\\
0 & \text{for } R > (1 + q)\sigma
\end{cases}
$$ (eq:AO)

where $\sigma$ is the diameter of the large particles, $q$ is the size ratio between small and large particles, and $R$ is the distance between the two large particles. Interestingly, it has been demonstrated (see *e.g.* [](doi:10.1016/S0370-1573(00)00141-1) and references therein) that Eq. [](#eq:AO) is exact if $q < q^* = 2\sqrt{3} / 3 - 1 \approx 0.155$, *i.e.* there are no higher-order terms in the PMF, even when the system contains more than two large particles[^AO_exact].

In more general cases, the many-body effective interaction cannot be computed, so that it is common to resort to approximations, which most of the times amount to writing the integral appearing in Eq. [](#eq:CG_H) as a sum of contributions due to two-body, three-body, *etc.*, interactions, and only retaining the first terms (often the two-body term only).

Many computational methods have been developed to estimate the PMF, or a "good-enough" approximation thereof. Here I will quickly present some of the ideas underlying these methods.

[^FS_depletion]: See [Francesco Sciortino's notes](https://www.roma1.infn.it/~sciortif/didattica/SOFTSTRUTTURA/SOFTSTRUTTURA/forze-entropiche.pdf) for details.
[^AO_exact]: The value of $q^*$ has a geometric explanation: indeed, if $q < q^*$, a small sphere can pass through the free space formed by three large spheres put in contact with each other in an equilateral configuration.

## Correlation Function Approaches

The correlation function approaches aim to parameterize coarse-grained effective potentials to reproduce specific structural properties, such as radial distribution functions, obtained from atomistic simulations. These methods often employ iterative techniques to refine the PMF, so that the CG model accurately represents the structural correlations of the atomistic system.

### Direct Boltzmann Inversion (DBI)

Direct Boltzmann Inversion is the simplest approach to derive CG potentials directly from atomistic distribution functions. For a pair interaction, the CG potential is given by:

$$
V_\text{CG}(R) = -k_B T \ln g(M(\{\vec r_j\})),
$$

where $g(M(\{\vec r_j\}))$ is the radial distribution function of the CG variables evaluated in the FG system. This potential corresponds to the pair potential of mean force, which effectively accounts for interactions mediated by the surrounding environment, and is exact only in the dilute limit, where many-body interactions are unlikely. Therefore, this method does not work well in dense systems, or systems where interactions are strongly coupled.

### Iterative Boltzmann Inversion (IBI)

To address the limitations of DBI, Iterative Boltzmann Inversion refines the potential iteratively. The goal is to adjust the CG potential until the radial distribution function of the CG model matches the atomistic one, so that the final pair PMF takes implicitly into account at least some of the many-body correlations that are present in the system. The iterative update for the potential is:

$$
V_\text{CG}^{(n+1)}(R) = V_\text{CG}^{(n)}(R) + k_B T \ln \frac{g^{(n)}_\text{CG}(R)}{g(M(\{\vec r_j\}))},
$$

where $g^{(n)}_\text{CG}(R)$ is the RDF obtained by simulating the CG model interacting through $V_\text{CG}^{(n)}(R)$, and $g(M(\{\vec r_j\}))$ is the target RDF.

```{figure} figures/IBI.png
:name: fig:IBI
:align: center
:width: 600px

Optimization of the intermolecular RDF for a melt of polyisoprene 9-mers by using IBI. The RDF of iteration 1 corresponds to the initial potential guess, the direct Boltzmann inversion of the intermolecular target RDF. The quality of the trial RDFs improves very fast. After the third iteration (shown), the trial RDFs match the target within line thickness (not shown any more). Taken from [](doi:10.1002/jcc.10307).
```

This process continues until the two radial distribution functions converge within some accuracy. [](#fig:IBI) shows an example.

To conclude this part, I will mention that there exist other, often more refined, methods based on correlation function approaches, such as the Inverse Monte Carlo (IMC) approach, for which I refer you to [](doi:10.1063/1.4818908) and references therein.

## Variational approaches

Variational approaches focus on systematically deriving a CG interaction potential by minimising a specific functional. In general, the approaches introduced here are very flexible, since the functionals to be minimised are independent of the specific form used to model the potential, and therefore there is great freedom in choosing how to optimise the PMF.

### Force-Matching

One of the most common variational approaches is force-matching, where the CG potential is parameterized to reproduce the forces observed in atomistic simulations. To determine the CG potential, the force-matching approach minimizes the sum of the squared differences between the FG force acting on each CG bead $\vec f_I(\{\vec r_j\})$[^FG_force] and the force as computed by deriving the trial CG energy with respect to the position of bead $I$, $\vec F_I(\{ \vec R_J \}) = -\frac{\partial V_\text{trial}}{\partial \vec R_I}$:

$$
\begin{split}
\chi^2[V_\text{trial}] & = \frac{1}{3N} \left\langle \sum_{I=1}^N \left| \vec f_I(\{\vec r_j\}) - \vec F_I(\vec M(\{ \vec r_j \})) \right|^2 \right\rangle\\
&= \chi^2[V_\text{CG}] + \int d\{\vec R_J\} \, P_R(\{ \vec R_J \}) \frac{1}{3N} \sum_{I=1}^N |\vec f^\text{avg}_I(\{ \vec R_J \}) - \vec F_I(\{ \vec R_J \})|^2 \\
&\geq \chi^2[V_\text{CG}],
\end{split}
$$ (eq:force-matching)

where $V_\text{trial}(\{ \vec R_J \})$ is the PMF we wish to optimise, $V_\text{CG}$ is the target PMF, the average is performed over the FG canonical ensemble, and $\vec f^\text{avg}_I(\{ \vec R_J \}) \equiv \langle \vec f_I(\{\vec r_j\}) \rangle_{\{ \vec R_J \}} = -\frac{\partial V_\text{CG}}{\partial \vec R_I}$ is the average of the FG force over the FG configurations that map onto $\{ \vec R_J \}$ (the "mean force").

Traditionally, Eq. [](#eq:force-matching) has been solved by expanding the CG potential in a chosen basis set, $\{ \phi_i(\{ \vec R_J \}) \}$:

$$
V_\text{trial}(\{ \vec R_J \}) = \sum_i c_i \phi_i(\{ \vec R_J \}),
$$

where $c_i$ are the coefficients to be determined, so that the minimization of $\chi^2$ with respect to the coefficients $c_i$ yields a linear system of equations, allowing the determination of the CG potential.

However, recently, machine-learning approaches have been employed to directly obtain the many-body PMF. The idea, introduced in [](doi:10.1021/acscentsci.8b00913) is to use neural networks (NNs) to represent $V_\text{trial}$, since NNs can approximate any smooth function.

```{figure} figures/force_matching.png
:name: fig:force_matching
:align: center
:width: 700px

Machine-learned coarse-graining of dynamics in a rugged 2D potential. (a) Two-dimensional potential used as a toy system. (b) Exact free energy along $x$. (c) Instantaneous forces and the learned mean forces compared to the exact forces. Here "feature regression" is a least-square fitting function, and regularized and unregularized CGnet models refer to NN models that treat the portions that are outside of the training data in different ways. The unit of force is $k_BT$, with the unit of length set to 1. (d) Free energy (PMF) along $x$ predicted using feature regression, and CGnet models compared to the exact free energy. Free energies are also computed from histogramming simulation data directly, using the underlying 2D
trajectory, or simulations run with the feature regression and CGnet models (dashed lines). Taken from [](doi:10.1021/acscentsci.8b00913).
```

[](#fig:force_matching) shows a simple example, where the algorithm dubbed *CGnet* was able to learn the 1D representation of a "rugged" 2D interaction potential. The same technique has been applied to more realistic cases, such as proteins ([](doi:10.1038/s41467-023-41343-1), see [](#fig:force_matching_proteins)), or water ([](doi:10.1063/5.0139245)).

```{figure} figures/force_matching_proteins.png
:name: fig:force_matching_proteins
:align: center
:width: 700px

Structures obtained from CG simulations of the protein-specific model (orange) and the multi-protein model (blue), compared to their respective experimental structures (gray). Here the CG description retains only the position of the $C^\alpha$ atoms. Taken from [](doi:10.1038/s41467-023-41343-1).
```

[^FG_force]: $\vec f_I(\{\vec r_j\}) = \sum_{i \in I} \vec f_i(\{ \vec r_j\})$ if the mapping is linear and each atom contributes to at most one CG site.

### Relative Entropy Minimization

An alternative variational approach minimizes the relative entropy, $S_\text{rel}$, between the atomistic and CG probability distributions, which is given by the so-called Kullback-Leibler (KL) divergence (introduced in [](doi:10.1214/aoms/1177729694)):

$$
S_\text{rel}[V_\text{trial}] = k_B \int d \{ \vec R_J \} \, P_R(\{ \vec R_J \}) \ln \frac{P_R(\{ \vec R_J \})}{P_\text{trial}(\{ \vec R_J \})} \geq S_\text{rel}[V_\text{CG}] = 0,
$$ (eq:KL)

where $P_R(\{ \vec R_J \})$ is the mapped FG distribution defined in Eq. [](#eq:CG_P), and $P_\text{trial}(\{ \vec R_J \}) \propto \exp(-\beta V_\text{trial}(\{ \vec R_J \}))$ is the equilibrium distribution of the CG model interacting through $V_\text{trial}$. $S_\text{rel}[V_\text{trial}]$ vanishes only if $V_\text{trial} = V_\text{CG}$ (up to a constant). Interestingly, this approach has been shown to be equivalent to many of the methods that make use of correlation functions (such as IBI and IMC), in some sense providing a unified framework, as well as a theoretical justification, for these techniques (see [](doi:10.1063/1.4818908) and references therein).

From an information theory point of view, the KL divergence can also be applied to estimate the loss of information associated to the coarse-graining procedure in itself. Indeed, by using the equilibrium distributions $p_r(\{ \vec r_j \})$ and $P_R(\{ \vec M_I(\{ \vec r_j \}) \})$ in Eq. [](#eq:KL), it is possible to obtain a quantity that is function of the mapping operator only, $S_\text{rel} = S_\text{rel}(\vec M)$. As suggested in [](doi:10.1021/acs.jctc.0c00676), this quantity is a measure of the information content retained by the CG description. By minimising it, it is possible to find the optimal mapping that, given the chosen resolution, retains the maximum amount of information on the statistical properties of the FG system, or, in other words, the FG degrees of freedom (or the combinations thereof) that are more important in the determination of the behaviour of the original system.

# Top-down models

Top-down coarse-grained (CG) models derive their interactions from experimental observables or generic physical principles rather than atomistic-level details. Unlike bottom-up approaches, which aim to approximate the many-body potential of mean force (PMF) from a more detailed model, top-down models focus on reproducing emergent properties or large-scale behavior observed in experiments. These models are particularly useful for systems where fine-grained details are not critical, or when computational efficiency is a priority. An example we have seen is the [HP model](#sec:HP_model), where the idea was to develop a very fast model that retained the minimal set of ingredients required to reproduce some properties of the target system (*i.e.* the segregation of hydrophobic residues in the protein core, the formation of "ordered" secondary structure, *etc.*).

The philosophy behind top-down CG modeling can be categorized into two main types: generic and chemically specific. Generic models aim to capture universal physical principles without explicitly addressing the chemical identity of the system. They often use low-resolution representations and simplified potentials to explore broad phenomena, such as the role of hydrophobic interactions in protein folding or the impact of chain stiffness in DNA condensation. In contrast, chemically specific models target the properties of a specific system, such as a lipid bilayer or a particular protein, and are parameterized using experimental data. These models aim to reproduce observed structural or thermodynamic features, such as density, bilayer rigidity, or melting temperatures, by carefully tuning interaction potentials.

The derivation of top-down CG models begins with the selection of a coarse-grained representation, where "sites" are defined to represent groups of atoms or molecules. The choice of resolution depends on the phenomenon of interest—for example, treating entire proteins as single particles versus focusing on the behavior of individual amino acids. Once the representation is established, the interactions between these sites are parameterized. In generic models, this process is guided by physical intuition, with potentials chosen to explore specific features of the system, such as peptide secondary structure preferences. For chemically specific models, the parameterization process incorporates experimental data. The [Martini model](doi:10.1039/C3CS60093A), for instance, assigns interaction strengths based on the partitioning behavior of compounds between aqueous and hydrophobic phases.

Given the philosophy summarised above, the derivation of top-down CG models cannot be done in a systematic way, as it mostly relies on physical intuition. Therefore, I will provide one example of a successful top-down model. This is a very biased example, since I have been working with (and, in part, developing) this particular model for more than 10 years.

## The Martini model

```{warning}TODO: add CG models for protein simulations.
```
