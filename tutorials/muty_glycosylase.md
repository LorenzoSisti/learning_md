---
title: Analysing a MD trajectory with MDAnalysis
exports:
   - format: pdf
---

:::{note}
This tutorial is adapted from a paper by Alessio Olivieri and Marco D'Abramo (Department of Chemistry, Sapienza University of Rome). Its structure is based - to make the tutorial easily readable and modular - on a Jupyter Notebook.
:::

This example will guide you through the process of analysing a protein MD trajectory in absence and presence of the protein physiological ligand, and will hopefully show the power and applications of (even very basic) trajectory processing tools. In addition to the most basic tools, we will see how to apply PCA to MD trajectories.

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

