# Installation

This guide provides step-by-step instructions for compiling and running GROOPS from scratch.

- [General information](#general-information)
- [Microsoft Windows](#microsoft-windows)
- [Linux](#linux)
- [macOS](#macos)


## Overview

GROOPS builds on a small set of required libraries and supports optional dependencies for extended features, parallel execution, and data visualization. The platform-specific instructions below cover how to install them.

GROOPS requires the following libraries to build and run:

- [Expat](https://libexpat.github.io) for parsing XML files
- An implementation of the Basic Linear Algebra (BLAS)/Linear Algebra Package (LAPACK), such as
  [OpenBLAS](https://github.com/xianyi/OpenBLAS) or
  [Intel MKL](https://software.intel.com/content/www/us/en/develop/tools/math-kernel-library.html)

Optional libraries and tools add extra capabilities and are not required for a basic installation:

- [NetCDF](https://www.unidata.ucar.edu/software/netcdf) for reading and writing NetCDF files
- [zlib](https://zlib.net) for reading and writing compressed files
- [liberfa](https://github.com/liberfa/erfa) (Essential Routines for Fundamental Astronomy) for high-precision Earth rotation
- [fftw](https://www.fftw.org) for accelerating FFT computations.
- An implementation of the Message Passing Interface (MPI), such as [MPICH](https://www.mpich.org/) or [Microsoft MPI](https://docs.microsoft.com/en-us/message-passing-interface/microsoft-mpi), to run resource-intensive tasks in parallel across distributed systems
- [Generic Mapping Tools (GMT)](https://www.generic-mapping-tools.org/) for visualizing data sets

---

## General information

- GROOPS is continuously developed, so we recommend updating regularly to the latest **main branch**.
  The easiest way to do this is by creating a `git clone` as described in the following installation
  instructions, and then updating it regularly with `git pull`.
  Occasional releases are published, but they are no more tested or stable than main.
  The main reason is to make precompiled Windows binaries available.

- Using GROOPS also requires **additional data**, which are updated daily on our
  [FTP server](https://ftp.tugraz.at/pub/ITSG/groops/).
  You can download it either from the data directory or as a single large
  [zip file](https://ftp.tugraz.at/pub/ITSG/groops/data.zip) with the same contents.

- Matrix operations in BLAS/LAPACK can run across multiple threads.
  Set `OPENBLAS_NUM_THREADS` or `OMP_NUM_THREADS` to the number of CPU cores on your machine.
  When running GROOPS in parallel with MPI, however, threaded BLAS/LAPACK libraries can oversubscribe cores and conflict with MPI processes,
  hurting performance. In that case, set the number of threads to `1`.

---

## Microsoft Windows

GROOPS does not run natively on Windows, so it must be installed using a Linux-like environment. There are two options:

- **Option A (Windows Subsystem for Linux – WSL):** Recommended if you have some experience with Linux or need maximum performance.
- **Option B (MSYS2):** Recommended if you prefer a lightweight setup without a full Linux subsystem.

### Option A: Using Windows Subsystem for Linux (WSL)

1. Open PowerShell in administrator mode by right-clicking and selecting "Run as administrator" and type:
   ```bash
   wsl --install
   ```
   See [How to install Linux on Windows with WSL](https://learn.microsoft.com/en-us/windows/wsl/install).

2. Next, follow the installation instructions for [Linux](#linux) (Ubuntu) on this page.

> [!TIP]
> Store your GROOPS installation and data inside the Linux file system (e.g., `/home/<username>`) rather than on `/mnt/c/`.
> Accessing Windows drives from WSL is significantly slower. See [Working across Windows and Linux file systems](https://learn.microsoft.com/en-us/windows/wsl/filesystems) for details.

### Option B: via MSYS2

This installation guide assumes that the GROOPS source code is located in `C:\groops`.

1. Download the [MSYS2](https://www.msys2.org) installer and follow the [installation guide](https://www.msys2.org/#installation).

2. After successful installation, open the **MSYS2 UCRT64 terminal** through `Start Menu > MSYS2 > MSYS2 UCRT64`.

> [!IMPORTANT]
> The command prompt in the terminal window should read `username@hostname UCRT64`.

3. Install dependencies and build tools:

   ```bash
   pacman -Suy
   pacman -S git mingw-w64-ucrt-x86_64-toolchain mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-gcc-fortran \
             expat mingw-w64-ucrt-x86_64-openblas \
             mingw-w64-ucrt-x86_64-ninja
   # optional packages:
   pacman -S mingw-w64-ucrt-x86_64-qt6-base mingw-w64-ucrt-x86_64-qt6-svg \
             mingw-w64-ucrt-x86_64-msmpi mingw-w64-ucrt-x86_64-netcdf mingw-w64-ucrt-x86_64-fftw\
             mingw-w64-ucrt-x86_64-meson
   ```
   Optional packages are not required for the installation, but are needed to enable the full functionality of GROOPS.
   If a package is missing, please check whether the remaining packages can still be installed.

4. Get the source code:

   ```bash
   cd /c
   git clone https://github.com/groops-devs/groops.git
   ```

5. *(Optional)* Download and install the latest release of [liberfa](https://github.com/liberfa/erfa):

   ```bash
   cd /c
   git clone https://github.com/liberfa/erfa
   cd /c/erfa
   meson setup builddir/
   ninja -C builddir/
   meson install -C builddir/
   ```

6. *(Optional)* Install Generic Mapping Tools (GMT):
   The Generic Mapping Tools (GMT) enable the generation of high-quality figures.
   GMT provides [Windows binaries](https://github.com/GenericMappingTools/gmt/releases) which can be easily installed.

7. *(Optional)* Install Microsoft MPI:
   Download and install [Microsoft MPI](https://docs.microsoft.com/en-us/message-passing-interface/microsoft-mpi).

8. Compile and install GROOPS:

   ```bash
   mkdir -p /c/groops/source/build && cd /c/groops/source/build
   cmake .. -G "Ninja" -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="/c/groops"
   ninja && ninja install
   ```

9. Install the Graphical User Interface (GUI):

   ```bash
   mkdir -p /c/groops/gui/build && cd /c/groops/gui/build
   cmake .. -G "Ninja" -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="/c/groops"
   ninja && ninja install
   # create Desktop icon
   MSYS=winsymlinks ln -s /c/groops/bin/groopsGui.exe "$(cygpath -D)/groopsGui"
   ```

   Alternatively precompiled Windows binaries are available with each
   [Release](https://github.com/groops-devs/groops/releases).

10. Add path of the executables to your system PATH:

    10.1. Open the menu: Press the Windows key, type 'environment variables',
          and select Edit environment variables for your account.

    10.2. In the environment variables window, select `Path` and click `Edit...`.
          A pop-up window will appear where you can add the following directories to your system path:

    ```text
    C:\msys64\ucrt64\bin
    C:\groops\bin
    C:\Program Files\Microsoft MPI\Bin
    ```

    Keep the `ucrt64` path as the first entry in the list.

---

## Linux

This installation guide assumes that the GROOPS source code is located in `$HOME/groops`.

1. **Install dependencies and build tools:**
   Most Linux distributions provide all required packages through their standard package managers
   (some may require enabling additional repositories). Since package names vary by distribution
   and change over time, check your distribution's documentation for the exact names.

   Optional packages are not required for the installation, but are needed to enable the full functionality of GROOPS.
   If a package is missing, please check whether the remaining packages can still be installed.

   - **Ubuntu & Debian** (`apt`)
     ```bash
     sudo apt update
     sudo apt install git g++ gfortran cmake ninja-build libexpat1-dev libopenblas-dev qt6-base-dev qt6-svg-dev
     # optional packages:
     sudo apt install libnetcdf-dev liberfa-dev mpi-default-dev gmt gmt-gshhg libfftw3-dev
     ```

   - **Fedora** (`dnf`)
     ```bash
     sudo dnf check-update
     sudo dnf install git gcc-c++ gcc-fortran cmake ninja-build expat-devel openblas-devel qt6-qtbase-devel qt6-qtsvg-devel
     # optional packages:
     sudo dnf install netcdf-devel erfa-devel openmpi-devel GMT gshhg-gmt-nc4 fftw-devel
     ```

   - **openSUSE** (`zypper`)
     ```bash
     sudo zypper refresh
     sudo zypper install git gcc-c++ gcc-fortran cmake ninja libexpat-devel openblas-devel qt6-base-devel qt6-svg-devel
     # optional packages:
     sudo zypper install netcdf-devel erfa-devel openmpi-devel gmt fftw3-devel
     ```

   - **Arch Linux** (`pacman`)
     ```bash
     sudo pacman -Syu
     sudo pacman -S git gcc gcc-fortran cmake ninja expat openblas qt6-base qt6-svg
     # optional packages:
     sudo pacman -S netcdf erfa openmpi gmt fftw
     ```

2. Get the source code:

   ```bash
   cd $HOME
   git clone https://github.com/groops-devs/groops.git
   ```

3. Compile and install GROOPS:

   ```bash
   mkdir -p $HOME/groops/source/build && cd $HOME/groops/source/build
   cmake .. -G "Ninja" -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$HOME/groops
   ninja && ninja install
   ```

4. Compile and install the Graphical User Interface (GUI):

   ```bash
   mkdir -p $HOME/groops/gui/build && cd $HOME/groops/gui/build
   cmake .. -G "Ninja" -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$HOME/groops
   ninja && ninja install
   ```

5. Add path of the executables to your system PATH:
   ```bash
   echo 'export PATH="$PATH:$HOME/groops/bin"' >> "$HOME/.bashrc"
   source "$HOME/.bashrc"
   ```

---

## macOS

The installation procedure for macOS relies on the [Homebrew](https://brew.sh) package manager.
You can install it in various ways, following the [installation instructions](https://docs.brew.sh/Installation).
This guide assumes that the GROOPS source code is located in `$HOME/groops`.

1. Install dependencies and build tools:

   ```bash
   brew update
   brew install gcc cmake openblas expat ninja qt@6
   # optional packages:
   brew install gmt openmpi netcdf erfa
   ```
   Optional packages are not required for the installation, but are needed to enable the full functionality of GROOPS.
   If a package is missing, please check whether the remaining packages can still be installed.

2. Get the source code:

   ```bash
   cd $HOME
   git clone https://github.com/groops-devs/groops.git
   ```

3. Compile and install GROOPS:

   ```bash
   mkdir -p $HOME/groops/source/build && cd $HOME/groops/source/build
   cmake .. -G "Ninja" -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$HOME/groops \
     -DCMAKE_PREFIX_PATH="/opt/homebrew;/opt/homebrew/opt/openblas" \
     -DCMAKE_Fortran_COMPILER="/opt/homebrew/bin/gfortran"
   ninja && ninja install
   ```

4. Compile and install the Graphical User Interface (GUI):

   ```bash
   mkdir -p $HOME/groops/gui/build && cd $HOME/groops/gui/build
   cmake .. -G "Ninja" -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$HOME/groops \
            -DCMAKE_PREFIX_PATH="/opt/homebrew/opt/qt@6"
   ninja && ninja install
   ```

5. Add path of the executables to your system PATH:

   ```bash
   echo 'export PATH="$PATH:$HOME/groops/bin"' >> "$HOME/.zshrc"
   source "$HOME/.zshrc"
   ```
---

## Disabling external source files

Some features in GROOPS rely on bundled external source code, which may have different licenses than GROOPS itself.
Details on these licenses can be found in the corresponding [README](source/external/README.md) file in the repository.

To exclude these external source files from compilation, pass the corresponding `DISABLE_*` variables to CMake during configuration—for example:

```bash
cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$HOME/groops -DDISABLE_IERS=TRUE
```

Available variables are
- `DISABLE_HWM14`,
- `DISABLE_NRLMSIS`,
- `DISABLE_JB2008`,
- `DISABLE_IGRF`,
- `DISABLE_IERS`,
- `DISABLE_ERFA`,
- `DISABLE_Z`,
- `DISABLE_NETCDF`,
- `DISABLE_FFTW`.

Instead of passing them to CMake, they can also be defined in [source/base/portable.h](source/base/portable.h).
