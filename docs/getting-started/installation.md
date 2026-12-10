# Installation Guide

## Requirements

- **Python**: 3.10 or higher
- **Operating System**: macOS, Linux, or Windows (OpenMM platform availability depends on the operating system)
- **Core dependencies**: NumPy, Biotite, synth-nmr, and SciPy

## Installation Methods

### PyPI (Recommended)

The easiest way to install synth-pdb is via PyPI:

```bash
pip install synth-pdb
```

This installs:
- The `synth-pdb` command-line tool
- The `synth_pdb` Python library
- Dependencies for core structure generation and validation

Optional integrations are available as package extras:

| Extra | Adds | Install command |
|---|---|---|
| `physics` | OpenMM minimization and docking preparation | `pip install "synth-pdb[physics]"` |
| `saxs` | SAXS calculations through synth-saxs | `pip install "synth-pdb[saxs]"` |
| `cryo-em` | SciPy density filtering and MRC output for generated maps | `pip install "synth-pdb[cryo-em]"` |
| `acceleration` | Optional Numba JIT for geometry routines | `pip install "synth-pdb[acceleration]"` |
| `full` | Optional physics, SAXS, Cryo-EM, visualization, ML, and local LLM integrations | `pip install "synth-pdb[full]"` |

### From Source

For development or to get the latest features:

```bash
git clone https://github.com/elkins-lab/synth-pdb.git
cd synth-pdb
pip install -e .
```

The `-e` flag installs in "editable" mode, so changes to the source code are immediately reflected.

### Development Installation

To install with development dependencies (testing, linting, etc.):

```bash
git clone https://github.com/elkins-lab/synth-pdb.git
cd synth-pdb
pip install -e ".[dev]"
```

## Optional Dependencies

### OpenMM (Physics Engine)

For energy minimization and MD equilibration:

```bash
pip install "synth-pdb[physics]"
```

Or via conda (recommended for Apple Silicon):

```bash
conda install -c conda-forge openmm
```

!!! caution "OpenMM Version Warning"
    Versions **8.5.0** and **8.5.1** have known memory leaks. `synth-pdb` excludes these versions. Please ensure you are using **8.4.x** or older for production workloads.

!!! tip "Apple Silicon Users"
    OpenMM on M1/M2/M3/M4 Macs supports GPU acceleration via OpenCL/Metal, providing 5x speedup over CPU.

### Numba (JIT Compilation)

For optional JIT acceleration when installing from a source checkout:

```bash
pip install "synth-pdb[acceleration]"
```

## Verification

Verify your installation:

```bash
synth-pdb --version
```

Expected output (the number matches your installed release):
```
synth-pdb 2.0.0
```

Test basic functionality:

```bash
synth-pdb --length 5 --output test.pdb
```

This should create a `test.pdb` file in the current directory.

## Troubleshooting

### ImportError: No module named 'openmm'

If you see this error when using `--minimize` or docking mode:

```bash
pip install "synth-pdb[physics]"
```

Or skip minimization:

```bash
synth-pdb --length 10  # Works without OpenMM
```

### Apple Silicon: OpenMM Not Found

Use conda instead of pip:

```bash
conda install -c conda-forge openmm
```

### Windows: Long Path Issues

Enable long paths in Windows:

```powershell
# Run as Administrator
New-ItemProperty -Path "HKLM:\SYSTEM\CurrentControlSet\Control\FileSystem" -Name "LongPathsEnabled" -Value 1 -PropertyType DWORD -Force
```

## Next Steps

- [Quick Start Guide](quickstart.md) - Generate your first structure
- [First Structure Tutorial](first-structure.md) - Detailed walkthrough
