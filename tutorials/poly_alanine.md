---
title: Simulating a polypeptide with GROMACS
exports:
   - format: pdf
---

:::{note}
This tutorial is adapted from a tutorial by Letizia Tavagnacco (CNR-ISC, Department of Physics, Sapienza University of Rome). Its structure follows Justin Lemkul's [lysozyme tutorial](http://www.mdtutorials.com/gmx/lysozyme/01_pdb2gmx.html).
:::

:::{warning}TODO
Add all the figures.
:::

This example will guide you through the process of setting up a simulation system containing a poly-alanine $\alpha$-helix in a box of water. Each step will contain an explanation of input and output, using typical settings for general use.

A typical molecular dynamics (MD) simulation follows the same sequence of steps:

| Stage | What happens | GROMACS modules |
|---|---|---|
| System preparation | Obtain the structure, generate the topology, define the simulation box | `pdb2gmx`, `editconf` |
| Solvation / neutralization | Solvate the box, add co-solutes or ions | `solvate` |
| Energy minimization | Remove steric clashes and improper geometry | `grompp -f mini.mdp`, `mdrun` |
| Equilibration | Heat the system to the desired temperature with velocity assignment, then equilibrate temperature and pressure | `grompp -f nvt350.mdp`, `grompp -f npt350.mdp`, `mdrun` |
| Production | Run for an appropriate time scale | `grompp -f md350.mdp`, `mdrun` |
| Analysis | Manipulate the trajectory; compute RMSD, radius of gyration, hydrogen bonds, RDFs, ... | `trjconv`, `rms`, `gyrate`, `rdf`, `hbond` |

(sec:polyala-basics)=
## Some GROMACS basics

With the release of version 5.0 of GROMACS, all of the tools are essentially modules of a binary named `gmx`. This is a departure from previous versions, wherein each of the tools was invoked as its own command. In 5.0, this still works via symlinks, but they will go away in future versions, so it is best to get accustomed to the new way of doing things. To get help information about any GROMACS module, you can invoke either of the following commands:

```bash
gmx help (module)
```

or

```bash
gmx (module) -h
```

where `(module)` is replaced by the actual name of the command you're trying to issue. Information will be printed to the terminal, including available algorithms, options, required file formats, known bugs and limitations, etc. For new users of GROMACS, invoking the help information for common commands is a great way to learn about what each command can do. Now, on to the fun stuff!

(sec:polyala-structure)=
## Step 1: Get the structure

When available, start from an experimental structure, for instance from the [Protein Data Bank](https://www.rcsb.org/). In our example, we will instead build the $\alpha$-helix structure of an oligopeptide made of 10 alanine residues using VMD:

1. Open *Extensions → Modeling → Molefacture → Protein Builder*.
2. Insert the amino acid sequence.
3. Insert the dihedral angle values ($\phi = -57.8^\circ$ and $\psi = -47^\circ$).
4. Click *Build*.
5. Add an H atom to the N-terminus and force the tetrahedral geometry.
6. Change the H atom linked to the C-terminus into a hydroxyl group and remove the hydroxyl H.
7. Save the coordinates in PDB format, as `ALA10.pdb`.

% :::{figure} figures/polyALA/ALA10_helix.png
% :label: fig:ala10-helix
% :width: 50%
% The ALA10 $\alpha$-helix built with VMD.
% :::

(sec:polyala-topology)=
## Step 2: Prepare the topology

Always check your `.pdb` file: it will be used as the input for the first GROMACS module, `pdb2gmx`. The purpose of `pdb2gmx` is to generate three files:

1. the topology for the molecule;
2. a position restraint file;
3. a post-processed structure file.

The topology (`topol.top` by default) contains all the information necessary to define the molecule within a simulation. This information includes nonbonded parameters (atom types and charges) as well as bonded parameters (bonds, angles and dihedrals). Execute `pdb2gmx` by issuing the following command:

```bash
gmx pdb2gmx -f ALA10.pdb -o ALA10_proc.gro -ignh
```

You will be prompted to choose a force field and a water model. For this tutorial, select:

```text
8: CHARMM27 all-atom force field (CHARM22 plus CMAP for proteins)
1: TIP3P     TIP 3-point, recommended
```

The force field will contain the information that will be written to the topology. **This is a very important choice!** Always read thoroughly about each force field and decide which is most applicable to your situation.

The `-ignh` flag tells `pdb2gmx` to ignore the H atoms in the PDB file. Otherwise, if H atoms are present, they must be named exactly as the GROMACS force fields expect them to be.

:::{warning}
`pdb2gmx` is not magic: it cannot generate topologies for arbitrary molecules, only for the residues defined by the force field. We will see how to generate topologies for non-standard residues that are not$
:::

You have now generated three new files: `ALA10_proc.gro`, `topol.top` and `posre.itp`.

- `ALA10_proc.gro` is a GROMACS-formatted structure file that contains all the atoms defined within the force field (*i.e.* H atoms have been added to the amino acids). GROMACS can handle many different coordinate file formats.
- `topol.top` is the system topology.
- `posre.itp` contains the information used to restrain the positions of heavy atoms.

(sec:polyala-topology-file)=
### Understanding the topology

Let's look at what is in the output topology (`topol.top`). Using a plain text editor, inspect its contents. After several comment lines (preceded by `;`), you will find the following:

```text
; Include forcefield parameters
#include "charmm27.ff/forcefield.itp"
```

This line calls the parameters within the CHARMM force field. It is at the beginning of the file, indicating that all subsequent parameters are derived from this force field. The next important line is `[ moleculetype ]`:

```text
[ moleculetype ]
; Name            nrexcl
Protein_chain_X   3
```

The name `Protein_chain_X` defines the molecule name, based on the fact that the protein was labeled as chain X in the PDB file. The next section defines the `[ atoms ]` in the protein:

```text
[ atoms ]
;   nr  type  resnr residue  atom  cgnr   charge    mass  typeB  chargeB  massB
; residue   1 ALA rtp ALA  q +1.0
     1   NH3      1    ALA      N     1     -0.3  14.007
     2    HC      1    ALA     H1     2     0.33   1.008
     3    HC      1    ALA     H2     3     0.33   1.008
     4    HC      1    ALA     H3     4     0.33   1.008
     5   CT1      1    ALA     CA     5     0.21  12.011
```

The information is interpreted as follows:

- `nr`: atom number
- `type`: atom type
- `resnr`: amino acid residue number
- `residue`: the amino acid residue name
- `atom`: atom name
- `cgnr`: charge group number. Charge groups define units of integer charge; they aid in speeding up calculations.
- `charge`: charge. The `qtot` descriptor is a running total of the charge on the molecule.
- `mass`: mass
- `typeB`, `chargeB`, `massB`: used for free energy perturbation

Subsequent sections include `[ bonds ]`, `[ pairs ]`, `[ angles ]` and `[ dihedrals ]`.

The remainder of the file involves defining a few other useful/necessary topologies, starting with position restraints. The `posre.itp` file was generated by `pdb2gmx`; it defines a force constant used to keep atoms in place during equilibration (more on this later):

```text
; Include Position restraint file
#ifdef POSRES
#include "posre.itp"
#endif
```

The rest of the topology file is dedicated to defining other molecules and providing system-level descriptions. The next `moleculetype` (by default) is the solvent, in our case TIP3P water:

```text
; Include water topology
#include "charmm27.ff/tip3p.itp"
```

Ion parameters are included next:

```text
; Include topology for ions
#include "charmm27.ff/ions.itp"
```

Finally come the system-level definitions. The `[ system ]` directive gives the name of the system that will be written to output files during the simulation. The `[ molecules ]` directive lists all of the molecules in the system:

```text
[ system ]
; Name
Protein

[ molecules ]
; Compound        #mols
Protein_chain_X   1
```

:::{important}
The order of the listed molecules must exactly match the order of the molecules in the coordinate file. The names listed must match the `[ moleculetype ]` name of each species, not residue names or anything else.
:::

(sec:polyala-box)=
## Step 3: Define the unit cell and solvate

In this example, we are going to simulate a simple aqueous system. There are two steps:

1. Define the box dimensions using the `editconf` module.
2. Fill the box with water using the `solvate` module.

Let's define the box using `editconf`:

```bash
gmx editconf -f ALA10_proc.gro -o ALA10_box.gro -c -d 1.0 -bt cubic
```

The above command centers the peptide in the box (`-c`) and places it at least 1.0 nm from the box edge (`-d 1.0`). The box type is defined as a cube (`-bt cubic`).

Now that we have defined a box, we can fill it with solvent (water) using `solvate`:

```bash
gmx solvate -cp ALA10_box.gro -cs tip3p.gro -o ALA10_solv.gro -p topol.top
```

The configuration of the peptide (`-cp`) is contained in the output of the previous `editconf` step, and the configuration of the solvent (`-cs`) is part of the standard GROMACS installation. `solvate` keeps track of how many water molecules it has added, and writes this number to the topology. Take a look at the `[ molecules ]` directive at the end of `topol.top`:

```text
[ molecules ]
; Compound        #mols
Protein_chain_X   1
SOL               1679
```

:::{note} What about ions?
`pdb2gmx` sets up the peptide with charged termini: $\mathrm{NH_3^+}$ at the N-terminus (note `q +1.0` for residue 1 in the topology) and $\mathrm{COO^-}$ at the C-terminus. The net charge of the peptide is therefore zero, and no counterions are needed. In other cases (a charged protein, or a solution with salt), this is the step where you would add co-solutes or ions.
:::

(sec:polyala-em)=
## Step 4: Energy minimization

:::{important} Parameter files
The `grompp` steps below read four parameter (`.mdp`) files: `mini.mdp`, `nvt350.mdp`, `npt350.mdp` and `md350.mdp`. Make sure you have them in your working directory before you start.
:::

Before running the simulation, we must ensure that the system has no steric clashes or inappropriate geometry. The structure is relaxed through a process called energy minimization (EM).

Assemble the binary input using `grompp`, then run the minimization with `mdrun`:

```bash
gmx grompp -f mini.mdp -c ALA10_solv.gro -p topol.top -o mini.tpr
gmx mdrun -deffnm mini -v
```

The `-v` flag makes `mdrun` verbose, such that it prints its progress at every step. The `-deffnm` flag defines the file names of the input and output. We will get the following files:

- `mini.log`: ASCII-text log file of the EM process
- `mini.edr`: binary energy file
- `mini.trr`: binary full-precision trajectory
- `mini.gro`: energy-minimized structure

There are two very important factors to evaluate to determine whether EM was successful. The first is the potential energy $E_\text{pot}$, which should be negative and (for a simple protein in water) on the order of $10^5$–$10^6\ \text{kJ mol}^{-1}$ in magnitude, depending on the system size and the number of water molecules. Our system is small, so expect a value of roughly $-7 \times 10^4\ \text{kJ mol}^{-1}$. The second important feature is the maximum force, $F_\text{max}$, the target for which was set in `mini.mdp`: `emtol = 1000.0` indicates a target $F_\text{max}$ of no greater than $1000\ \text{kJ mol}^{-1}\ \text{nm}^{-1}$.

The `mini.edr` file contains all of the energy terms that GROMACS collects during EM. You can analyze any `.edr` file using the GROMACS `energy` module:

```bash
gmx energy -f mini.edr -o potential.xvg
```

At the prompt, select `Potential` and press Enter twice. The resulting plot should show a steady decrease and convergence of $E_\text{pot}$.

% :::{figure} figures/polyALA/potential.png
% :label: fig:ala10-potential
% :width: 60%
% Potential energy as a function of the energy minimization step.
% :::

(sec:polyala-equilibration)=
## Step 5: Equilibration

EM ensured that we have a reasonable starting structure, in terms of geometry and solvent orientation. Now we must equilibrate the solvent around the protein. If we were to attempt unrestrained dynamics at this point, the system might collapse. It needs to be brought to the temperature we wish to simulate, and the solvent must establish the proper orientation about the solute.

We will use the `posre.itp` file that `pdb2gmx` generated. Its purpose is to apply a position-restraining force on the heavy atoms of the protein (anything that is not a hydrogen). Movement is permitted, but only after overcoming a substantial energy penalty. The utility of position restraints is that they allow us to equilibrate our solvent around our protein, without the added variable of structural changes in the protein. The origin of the position restraints (the coordinates at which the restraint potential is zero) is provided via a coordinate file passed to the `-r` option of `grompp`.

(sec:polyala-nvt)=
### NVT equilibration

Equilibration is often conducted in two phases. The first phase is conducted under an NVT ensemble (constant number of particles, volume and temperature). The time frame for such a procedure depends on the contents of the system, but in NVT the temperature of the system should reach a plateau at the desired value. If the temperature has not yet stabilized, additional time will be required. Typically, 50–100 ps should suffice, and we will conduct a 100-ps NVT equilibration at 350 K for this exercise.

```bash
gmx grompp -f nvt350.mdp -c mini.gro -r mini.gro -p topol.top -o nvt350.tpr
gmx mdrun -deffnm nvt350 -v
```

Take note of a few parameters in `nvt350.mdp`:

- `gen_vel = yes`: initiates velocity generation. Using different random seeds (`gen_seed`) gives different initial velocities.
- `tcoupl = V-rescale`: the velocity-rescaling thermostat.
- `pcoupl = no`: pressure coupling is not applied.

Let's analyze the temperature progression, again using `energy` (select `Temperature`):

```bash
gmx energy -f nvt350.edr -o temperature.xvg
```

The temperature should quickly reach the target value (350 K) and fluctuate around it for the rest of the equilibration.

% :::{figure} figures/polyALA/temperature.png
% :label: fig:ala10-temperature
% :width: 60%
% Temperature during the 100-ps NVT equilibration at 350 K.
% :::

(sec:polyala-npt)=
### NPT equilibration

Prior to data collection, we must also stabilize the pressure (and thus also the density) of the system. Equilibration of pressure is conducted under an NPT ensemble (constant number of particles, pressure and temperature).

The `.mdp` file used for a 100-ps NPT equilibration is not drastically different from the parameter file used for NVT equilibration. Note the addition of the pressure coupling section, using the Parrinello-Rahman barostat. A few other changes:

- `continuation = yes`: we are continuing the simulation from the NVT equilibration phase.
- `gen_vel = no`: velocities are read from the trajectory.

We call `grompp` and `mdrun` just as we did for NVT equilibration. Note that we are now including the `-t` flag to include the checkpoint file from the NVT equilibration; this file contains all the necessary state variables to continue our simulation. To conserve the velocities produced during NVT, we must include this file. The coordinate file (`-c`) is the final output of the NVT simulation.

```bash
gmx grompp -f npt350.mdp -c nvt350.gro -r nvt350.gro -t nvt350.cpt -p topol.top -o npt350.tpr
gmx mdrun -deffnm npt350 -v
```

Let's analyze the pressure and density progression (select `Pressure` and `Density`, respectively):

```bash
gmx energy -f npt350.edr -o pressure.xvg
gmx energy -f npt350.edr -o density.xvg
```

The pressure fluctuates widely over the course of the equilibration, but this behaviour is not unexpected: what matters is its running average. The density, instead, should be stable over time.

% :::{figure} figures/polyALA/pressure_density.png
% :label: fig:ala10-npt
% Pressure (left) and density (right) during the 100-ps NPT equilibration at 350 K.
% :::

(sec:polyala-md)=
## Step 6: Production MD

Upon completion of the two equilibration phases, the system is now well equilibrated at the desired temperature and pressure. We are now ready to release the position restraints and run production MD for data collection. The process is just like we have seen before, as we will make use of the checkpoint file (which in this case now contains preserved pressure-coupling information) in `grompp`:

```bash
gmx grompp -f md350.mdp -c npt350.gro -t npt350.cpt -p topol.top -o ALA10_md350.tpr
gmx mdrun -deffnm ALA10_md350 -v
```

Once the run has finished, check that the temperature stayed at its target value:

```bash
gmx energy -f ALA10_md350.edr -o temperature_md.xvg
```

(sec:polyala-analysis)=
## Step 7: Analysis

Now that we have simulated our peptide, we should run some analysis on the system.

(sec:polyala-trjconv)=
### Trajectory manipulation

The first is `trjconv`, which is used as a post-processing tool to strip out coordinates, correct for periodicity, or manually alter the trajectory (time units, frame frequency, etc.). For this exercise, we will use `trjconv` to account for any periodicity in the system. The oligopeptide will diffuse through the unit cell and may appear "broken" or may "jump" across to the other side of the box. To account for such behaviour, issue the following:

```bash
gmx trjconv -s ALA10_md350.tpr -f ALA10_md350.xtc -o ALA10_md350_nopbc.xtc -pbc mol -center
```

Select `1` ("Protein") as the group to be centered and `0` ("System") for output. We will conduct all our analyses on this "corrected" trajectory.

(sec:polyala-rmsd)=
### RMSD

Let's look at structural stability first. GROMACS has a built-in utility for RMSD calculations called `rms`:

```bash
gmx rms -s ALA10_md350.tpr -f ALA10_md350_nopbc.xtc -o rmsd350.xvg -tu ns
```

Choose `4` ("Backbone") for both the least-squares fit and the group for the RMSD calculation. The `-tu` flag will output the results in terms of ns, even though the trajectory was written in ps. This is done for clarity of the output (especially if you have a long simulation). The output plot will show the RMSD relative to the structure present in the minimized, equilibrated system.

If we wish to calculate the RMSD relative to the helix built with VMD (after minimization), we can write:

```bash
gmx rms -s mini.tpr -f ALA10_md350_nopbc.xtc -o rmsd350_h.xvg -tu ns
```

% :::{figure} figures/polyALA/rmsd.png
% :label: fig:ala10-rmsd
% :width: 60%
% Backbone RMSD of ALA10 at 350 K.
% :::

(sec:polyala-rg)=
### Radius of gyration

The radius of gyration of a protein is a measure of its compactness. If a protein is stably folded, it will likely maintain a relatively steady value of $R_g$. If a protein unfolds, its $R_g$ will change over time. Let's analyze the radius of gyration of our peptide using the `gyrate` module:

```bash
gmx gyrate -s ALA10_md350.tpr -f ALA10_md350_nopbc.xtc -o RG_350K.xvg
```

Choose group `1` ("Protein") for the analysis.

% :::{figure} figures/polyALA/gyrate.png
% :label: fig:ala10-rg
% :width: 60%
% Radius of gyration of ALA10 at 350 K.
% :::

(sec:polyala-rdf)=
### Radial distribution function

To compute radial distribution functions (RDFs) between specific atoms, we first need to create the corresponding groups in an index file with `make_ndx`:

```bash
gmx make_ndx -f mini.tpr -o ALA.ndx
```

At the `make_ndx` prompt, type the following lines, one at a time, then `q` to save and quit:

```text
a N O OT1 OT2
a OW
a CB
q
```

These commands create three new groups: the peptide's backbone nitrogen and oxygen atoms (`N_O_OT1_OT2`), the water oxygens (`OW`) and the alanine methyl carbons (`CB`). We can now compute the RDF of water oxygens around the peptide's N and O atoms, and around the methyl carbons:

```bash
gmx rdf -s ALA10_md350.tpr -f ALA10_md350_nopbc.xtc -n ALA.ndx -ref 'group "N_O_OT1_OT2"' -sel 'group "OW"' -o RDF_O_N_wat_350
gmx rdf -s ALA10_md350.tpr -f ALA10_md350_nopbc.xtc -n ALA.ndx -ref 'group "CB"' -sel 'group "OW"' -o RDF_Cmet_wat_350K
```

(sec:polyala-hbond)=
### Hydrogen bonds

Finally, let's count the hydrogen bonds between the peptide and water, and within the peptide itself. Hydrogen bonds are identified with a donor–acceptor distance cutoff of 0.34 nm (`-r 0.34`) and an angle cutoff of 30° (`-a 30`):

```bash
gmx hbond -s ALA10_md350.tpr -f ALA10_md350_nopbc.xtc -num Hbonds_ALA-WAT_350K -a 30 -r 0.34
```

When prompted, select `1` ("Protein") and `12` ("Water") to count the protein–water hydrogen bonds. For the protein–protein hydrogen bonds, run:

```bash
gmx hbond -s ALA10_md350.tpr -f ALA10_md350_nopbc.xtc -num Hbonds_ALA-ALA_350K -a 30 -r 0.34
```

and select `1` ("Protein") twice.

:::{tip}
`gmx hbond` was rewritten in GROMACS 2023. If your version does not recognize the options above, run `gmx hbond -h` to check the new syntax, or use the old implementation via `gmx hbond-legacy`.
:::

(sec:polyala-exercises)=
## Possible variations

:::{exercise}
:label: ex:polyala-290K
Starting from the minimized structure (`mini.gro`), equilibrate the aqueous solution of poly-alanine in temperature and pressure at 290 K, as was done at 350 K. Plot the time evolution of the temperature during the NVT simulation and of the density during the NPT simulation. Calculate the RMSD, the radius of gyration, the end-to-end distance, the H-bonds distribution of the poly-alanine as a function of time.
:::
