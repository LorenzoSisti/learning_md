---
title: Simulating the Trp-cage  with GROMACS
exports:
   - format: pdf
---

:::{note}
This tutorial is adapted from a lecture by Marco D'Abramo (Department of Chemistry, Sapienza University of Rome). Its structure follows Justin Lemkul's [lysozyme tutorial](http://www.mdtutorials.com/gmx/lysozyme/01_pdb2gmx.html).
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

