# mito3D

**mito3D** is a simulation framework tailored for modeling the three-dimensional organization of the human mitochondrial genome (mtDNA).

The core simulation engine is written in **C++** and supports CPU execution. The C++ source code is adapted from previously developed framework for *E. coli* chromosome modeling:

> Delafrouz et al.  
> https://doi.org/10.64898/2026.05.20.726692

The repository also includes Python scripts for data processing and analysis, as well as a pipeline for generating 3D mtDNA structures from processed Hi-C data.

---

## Requirements

The main requirements are:

- CMake >= 3.5
- C++ compiler
- Python 3
- pandas
- NumPy

A Conda environment can be used to install both Python and CMake. For example:

```bash
conda create -n mito3d python=3 cmake pandas numpy
conda activate mito3d
```

---

## Compilation

First, make sure CMake and a compatible C++ compiler are available.

From the root directory of the repository, run:

```bash
cmake .
make
```

After successful compilation, the `mito3D` executable will be generated at:

```text
bin/mito3D
```

You can confirm that the program was compiled successfully by running:

```bash
bin/mito3D -h
```

---

## Running mito3D

To display all available command-line options:

```bash
bin/mito3D -h
```

An example Bash script is provided at:

```text
bash/mito3D.sh
```

The parameters in this script can be modified directly.

Alternatively, the script can be executed with:

```bash
bash/mito3D.sh interfile outfolder jobprefix fiberDensity knockinDist perRunConf totConf
```

where:

- `interfile` — input interaction file
- `outfolder` — output directory
- `jobprefix` — prefix used for the simulation job/output
- `fiberDensity` — fiber density used in the simulation
- `knockinDist` — knock-in distance
- `perRunConf` — number of conformations generated per run
- `totConf` — total number of conformations to generate

---

## Running the Pipeline

The repository also provides a pipeline for running the complete mito3D workflow.

The main input is processed Hi-C data generated using **Juicer Tools** at **500 bp resolution**.

The pipeline parameters can be modified to customize the simulation and analysis.

With the default settings, the generated 3D mtDNA structures are stored in:

```text
output/mtDna/fold/cor/
```

## Reference

If you use mito3D in your research, please cite the associated work.

---

## Contact

For questions about mito3D, please contact:

**Pourya Delafrouz**  
Lee Lab  
Fox Chase Cancer Center

Email: pouryadelafrouz@fccc.edu
