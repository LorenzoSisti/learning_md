---
title: Simulating the Trp-cage  with GROMACS
exports:
   - format: pdf
---

:::{note}
This tutorial is adapted from a lecture by Marco D'Abramo (Department of Chemistry, Sapienza University of Rome). Its structure follows Justin Lemkul's [lysozyme tutorial](http://www.mdtutorials.com/gmx/lysozyme/01_pdb2gmx.html).
:::

:::{warning}TODO
Add all the figures.
:::

This example will guide you through the process of setting up a simulation system containing the easily-foldable miniprotein Trp-cage in a box of water. Each step will contain an explanation of input and output, using typical settings for general use.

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

## Step 1: Get the structure

Let's start from an experimental structure: the [2JOF](https://www.rcsb.org/structure/2JOF) Trp-cage globular miniprotein. Save the file as a *.pdb* and move it to the folder with the simulation *.mdp* parameters.

(sec:polyala-topology)=
## Step 2: Prepare the topology

Always check your `.pdb` file: it will be used as the input for the first GROMACS module, `pdb2gmx`. The purpose of `pdb2gmx` is to generate three files:

1. the topology for the molecule;
2. a position restraint file;
3. a post-processed structure file.

The topology (`topol.top` by default) contains all the information necessary to define the molecule within a simulation. This information includes nonbonded parameters (atom types and charges) as well as bonded parameters (bonds, angles and dihedrals). Execute `pdb2gmx` by issuing the following command:

```bash
gmx pdb2gmx -f 2JOF.pdb -o 2JOF_proc.gro -ignh
```

You will be prompted to choose a force field and a water model. For this tutorial, select:

```text
10: CHARMM27 all-atom force field (CHARM22 plus CMAP for proteins)
1: TIP3P     TIP 3-point, recommended
```

The force field will contain the information that will be written to the topology. **This is a very important choice!** Always read thoroughly about each force field and decide which is most applicable to your situation.

The `-ignh` flag tells `pdb2gmx` to ignore the H atoms in the PDB file. Otherwise, if H atoms are present, they must be named exactly as the GROMACS force fields expect them to be.

:::{warning}
`pdb2gmx` is not magic: it cannot generate topologies for arbitrary molecules, only for the residues defined by the force field. We will see how to generate topologies for non-standard residues that are not included in the force field in another tutorial.
:::

You have now generated three new files: `2JOF_proc.gro`, `topol.top` and `posre.itp`.

- `2JOF_proc.gro` is a GROMACS-formatted structure file that contains all the atoms defined within the force field (*i.e.* H atoms have been added to the amino acids). GROMACS can handle many different coordinate file formats.
- `topol.top` is the system topology.
- `posre.itp` contains the information used to restrain the positions of heavy atoms.

(sec:polyala-box)=
## Step 3: Define the unit cell and solvate

In this example, we are going to simulate a simple aqueous system. There are two steps:

1. Define the box dimensions using the `editconf` module.
2. Fill the box with water using the `solvate` module.

Let's define the box using `editconf`:

```bash
gmx editconf -f 2JOF_proc.gro -o 2JOF_box.gro -c -d 1.0 -bt cubic
```

The above command centers the peptide in the box (`-c`) and places it at least 1.0 nm from the box edge (`-d 1.0`). The box type is defined as a cube (`-bt cubic`).

Now that we have defined a box, we can fill it with solvent (water) using `solvate`:

```bash
gmx solvate -cp 2JOF_box.gro -cs tip3p.gro -o 2JOF_solv.gro -p topol.top
```

The configuration of the peptide (`-cp`) is contained in the output of the previous `editconf` step, and the configuration of the solvent (`-cs`) is part of the standard GROMACS installation. `solvate` keeps track of how many water molecules it has added, and writes this number to the topology. Take a look at the `[ molecules ]` directive at the end of `topol.top` (the values displayed here are fictitious):

```text
[ molecules ]
; Compound        #mols
Protein_chain_X   1
SOL               1679
```

:::{note} What about ions?
At physiological pH the Trp-cage miniprotein is neutral, so no ions are needed to guarantee electroneutrality. Besides, we're interested in simulating the protein in pure water, hence no other ions are needed. **Important**: when simulating a protein for scientific purposes, you might want to add a physiological ion amount. 
:::

(sec:polyala-em)=
## Step 4: Energy minimization

:::{important} Parameter files
The `grompp` steps below read four parameter (`.mdp`) files: `mini.mdp`, `nvt.mdp`, `npt.mdp` and `prod.mdp`. Make sure you have them in your working directory before you start.
:::

Before running the simulation, we must ensure that the system has no steric clashes or inappropriate geometry. The structure is relaxed through a process called energy minimization (EM).

Assemble the binary input using `grompp`, then run the minimization with `mdrun`:

```bash
gmx grompp -f mini.mdp -c 2JOF_solv.gro -p topol.top -o mini.tpr
gmx mdrun -deffnm mini -v
```

The `-v` flag makes `mdrun` verbose, such that it prints its progress at every step. The `-deffnm` flag defines the file names of the input and output. We will get the following files:

- `mini.log`: ASCII-text log file of the EM process
- `mini.edr`: binary energy file
- `mini.trr`: binary full-precision trajectory
- `mini.gro`: energy-minimized structure

There are two very important factors to evaluate to determine whether EM was successful. The first is the potential energy $E_\text{pot}$, which should be negative and (for a simple protein in water) on the order of $10^5$–$10^6\ \text{kJ mol}^{-1}$ in magnitude.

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
gmx grompp -f nvt.mdp -c mini.gro -r mini.gro -p topol.top -o nvt.tpr
gmx mdrun -deffnm nvt -v
```

Take note of a few parameters in `nvt.mdp`:

- `gen_vel = yes`: initiates velocity generation. Using different random seeds (`gen_seed`) gives different initial velocities.
- `tcoupl = V-rescale`: the velocity-rescaling thermostat.
- `pcoupl = no`: pressure coupling is not applied.

Let's analyze the temperature progression, again using `energy` (select `Temperature`):

```bash
gmx energy -f nvt.edr -o temperature.xvg
```

The temperature should quickly reach the target value and fluctuate around it for the rest of the equilibration.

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
gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx mdrun -deffnm npt -v
```

Let's analyze the pressure and density progression (select `Pressure` and `Density`, respectively):

```bash
gmx energy -f npt.edr -o pressure.xvg
gmx energy -f npt.edr -o density.xvg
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
gmx grompp -f prod.mdp -c npt.gro -t npt.cpt -p topol.top -o 2JOF_prod.tpr
gmx mdrun -deffnm 2JOF_prod -v
```

Once the run has finished, check that the temperature stayed at its target value:

```bash
gmx energy -f 2JOF_prod.edr -o temperature_prod.xvg
```

(sec:polyala-analysis)=
## Step 7: Analysis

Now that we have simulated our peptide, we should run some analysis on the system.

(sec:polyala-trjconv)=
### Trajectory manipulation

The first is `trjconv`, which is used as a post-processing tool to strip out coordinates, correct for periodicity, or manually alter the trajectory (time units, frame frequency, etc.). For this exercise, we will use `trjconv` to account for any periodicity in the system. The oligopeptide will diffuse through the unit cell and may appear "broken" or may "jump" across to the other side of the box. To account for such behaviour, issue the following:

```bash
gmx trjconv -s 2JOF_prod.tpr -f 2JOF_prod.xtc -o 2JOF_prod_nopbc.xtc -pbc mol -center
```

Select `1` ("Protein") as the group to be centered and `0` ("System") for output. We will conduct all our analyses on this "corrected" trajectory.

(sec:polyala-rmsd)=
### RMSD

Let's look at structural stability first. GROMACS has a built-in utility for RMSD calculations called `rms`:

```bash
gmx rms -s 2JOF_prod.tpr -f 2JOF_prod_nopbc.xtc -o rmsd.xvg -tu ns
```

Choose `4` ("Backbone") for both the least-squares fit and the group for the RMSD calculation. The `-tu` flag will output the results in terms of ns, even though the trajectory was written in ps. This is done for clarity of the output (especially if you have a long simulation). The output plot will show the RMSD relative to the structure present in the minimized, equilibrated system.

% :::{figure} figures/polyALA/rmsd.png
% :label: fig:ala10-rmsd
% :width: 60%
% Backbone RMSD of ALA10 at 350 K.
% :::

(sec:polyala-rmsf)=
### RMSF

GROMACS has a built-in utility for RMSF calculations called `rmsf`:

```bash
gmx rmsf -s 2JOF_prod.tpr -f 2JOF_prod_nopbc.xtc -o rmsf.xvg -tu ns
```

Choose "C-alpha". The output plot will show the RMSF relative to each residue of the minimized, equilibrated structure.

(sec:polyala-rg)=
### Radius of gyration

The radius of gyration of a protein is a measure of its compactness. If a protein is stably folded, it will likely maintain a relatively steady value of $R_g$. If a protein unfolds, its $R_g$ will change over time. Let's analyze the radius of gyration of our peptide using the `gyrate` module:

```bash
gmx gyrate -s 2JOF_prod.tpr -f 2JOF_prod_nopbc.xtc -o rg.xvg
```

Choose group `1` ("Protein") for the analysis.

% :::{figure} figures/polyALA/gyrate.png
% :label: fig:ala10-rg
% :width: 60%
% Radius of gyration of ALA10 at 350 K.
% :::

(sec:polyala-hbond)=
### Hydrogen bonds

Finally, let's count the hydrogen bonds between the miniprotein and water, and within the miniprotein itself. Hydrogen bonds are identified with a donor–acceptor distance cutoff of 0.34 nm (`-r 0.34`) and an angle cutoff of 30° (`-a 30`):

```bash
gmx hbond -s 2JOF_prod.tpr -f 2JOF_prod_nopbc.xtc -num Hbonds_TRP-WAT -a 30 -r 0.34
```

When prompted, select `1` ("Protein") and `12` ("Water") to count the protein–water hydrogen bonds. For the protein–protein hydrogen bonds, run:

```bash
gmx hbond -s 2JOF_prod.tpr -f 2JOF_prod_nopbc.xtc -num Hbonds_TRP-TRP -a 30 -r 0.34
```

and select `1` ("Protein") twice.

:::{tip}
`gmx hbond` was rewritten in GROMACS 2023. If your version does not recognize the options above, run `gmx hbond -h` to check the new syntax, or use the old implementation via `gmx hbond-legacy`.
:::

