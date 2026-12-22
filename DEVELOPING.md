# Getting familiar with the GROOPS source code

GROOPS is designed so that its functionality can be easily extended
without requiring in-depth knowledge of GUI programming or manual HTML formatting.
Its object-oriented design avoids side effects and
leaves existing processing workflows untouched.

This guide covers the core workflow and design patterns you will encounter
when working on the C++ codebase.

- [Directory structure](#directory-structure)
- [Quick Start: Adding a new program](#quick-start-adding-a-new-program)
- [Core Concepts](#core-concepts)
- [Code Style & Naming Conventions](#code-style--naming-conventions)

---

## Directory structure

The `source/` directory is organized roughly in order of increasing dependencies
(from low-level utilities at the top to high-level executables at the bottom):

| Directory      | Purpose                                          |
| :---           | :---                                             |
| `base/`        | Matrices, vectors, time, coordinates, ...        |
| `external/`    | External scientific (Fortran) routines           |
| `parser/`      | XML, expression and string parsing               |
| `parallel/`    | MPI parallel computation                         |
| `inputOutput/` | Basic file handling and logging                  |
| `files/`       | Definition of GROOPS file formats                |
| `config/`      | Configuration handling and schema generation     |
| `classes/`     | Configurable classes                             |
| `misc/`        | Miscellaneous utilities and helper classes       |
| `plot/`        | Layers, axes, colorbars, and others for plotting |
| `gnss/`        | GNSS-specific processing and estimation          |
| `slr/`         | Satellite laser ranging (SLR) processing         |
| `programs/`    | Individual executable processing tasks           |
| `groops.cpp`   | Application entry point (`main()`)                                             |

To familiarize yourself with the codebase, start with a program in `programs/`,
trace which configurable classes are loaded via `readConfig()`,
and inspect the fundamental types and functions used from `base/`.

---

## Quick Start: Adding a new program

To add a new program that integrates with the GUI and documentation generator:

1. Make a copy of `source/programs/programTemplate.cpp`,
   replace the names accordingly, and implement your program logic and `readConfig()` calls.
2. Add the new `.cpp` file to `source/sourcesCXX.txt`.
3. Compile and install from the `source/build/` directory:
   ```bash
   ninja && ninja install
   ```
4. Run in the `groops/` directory:
   ```bash
   groops --xsd groops.xsd # Generate the GUI schema (requires groops in PATH)
   groops --doc docs/      # Generate the documentation into docs/
   ```

Once built, your program can be configured in the GUI
and included in the generated documentation.

> [!NOTE]
> **Pull Request:** Do **not** include `groops.xsd` or
> generated changes under `docs/` in your pull request.
> We generate those files automatically when a PR is merged.

---

## Core Concepts

### 1. Reading Configuration (`readConfig`)

Programs and configurable classes read parameters from `config.xml` using
the `readConfig()` template function:

```cpp
readConfig(config, "name", variable, CONFIG::MUSTSET, "defaultValue", "description");
```

If an element is omitted in `config.xml`:
- `CONFIG::MUSTSET`: Throws an exception.
- `CONFIG::OPTIONAL`: Leaves `variable` untouched (the default value serves as the prefilled value in the GUI).
- `CONFIG::DEFAULT`: Sets `variable` to `"defaultValue"`.

If a class element that can appear multiple times (unbounded) is omitted:
- `CONFIG::OPTIONAL`: Returns `nullptr`.
- `CONFIG::DEFAULT`: Constructs the class with empty or zero values.

#### Telling the GUI about the configuration elements
The GUI knows the configuration options from an XSD schema file. This can be generated with the command:
```bash
groops --xsd groops.xsd
```
With this command, GROOPS runs all registered classes (macro `GROOPS_REGISTER_CLASS`)
and programs (macro `GROOPS_REGISTER_PROGRAM`) until the line is reached:
```cpp
if(isCreateSchema(config)) return;
```
In config schema mode, `readConfig()` does not read an XML file, but instead generates a line in the XSD schema file.

#### Generating the documentation
In a similar way, the documentation is generated with the command:
```bash
groops --doc docs/
```

This command walks through all registered classes (`GROOPS_REGISTER_CLASS`)
and programs (`GROOPS_REGISTER_PROGRAM`), extracts the LaTeX documentation block
at the top of each source file, and builds parameter tables from `readConfig()`.
It generates:
- `classes.auto.tex`
- `programs.auto.tex`
- `general.parser.auto.tex`
- `general.fileFormat.auto.tex`

You can then compile the full manual with LaTeX (`pdflatex documentation.tex`).

The files in the `docs/html` directory are generated almost entirely automatically
from the LaTeX files. You should never edit the HTML files manually!

The magic is coded in `config/config.cpp` and `config/generateDocumentation.cpp`.
Normally, there is no need to make any changes there.

### 2. Parallelization (`Parallel::...`)

GROOPS uses **distributed-memory parallelization via MPI** across processes,
rather than shared-memory multithreading (`std::thread` or OpenMP),
as its primary multi-core/multi-node model. Each process (rank) has its own memory and communicates explicitly
via messages or collective operations over a communicator (`comm`).
This scales across multiple nodes in a cluster and avoids data races on shared memory.

The most important functions are:

- Process Queries:
  ```cpp
  UInt rank = Parallel::myRank(comm); // Current process rank (0 is main/master)
  UInt size = Parallel::size(comm);   // Total number of processes in comm
  ```

- Point-to-point communication:
  ```cpp
  Parallel::send(variable, toProcess, comm);
  Parallel::receive(variable, fromProcess, comm);
  ```

- Collective Operations:
  ```cpp
  Parallel::broadCast(variable, process, comm); // Broadcasts variable from `process` to all ranks
  Parallel::reduceSum(variable, process, comm); // Sums `variable` across ranks into `process`
  ```

- Loops: worker processes execute loop iterations in parallel
  while the master process (rank 0) coordinates and distributes work:

  ```cpp
  Parallel::forEach(count, [&](UInt i)
  {
    logInfo<<"loop index "<<i<<" at process "<<Parallel::myRank(comm)<<Log::endl;
  }, comm, TRUE/*timing*/);
  ```

  When filling a vector indexed by `i`:

  ```cpp
  std::vector<Double> data(count);
  Parallel::forEach(data, [&](UInt i)
  {
    data[i] = compute(i);
  }, comm, TRUE/*timing*/);
  // Note: `data` is assembled/complete on rank 0 (main/master).
  ```

  For a single-process loop that still benefits from GROOPS's timing output:

  ```cpp
  Single::forEach(count, [&](UInt i)
  {
    // Executed sequentially with timing support
  }, comm, TRUE/*timing*/);
  ```

If GROOPS is compiled without MPI support, `Parallel` functions are
stubbed to no-op/serial equivalents so your code still compiles and runs without
needing `#ifdef`.

### 3. Logging and Formatting

Use GROOPS's logging streams rather than raw `std::cout` / `std::cerr`
so messages are formatted consistently and written to the log file when configured:

```cpp
// Printed/logged only on the main (master) process
logStatus      <<"text"<<Log::endl;
logInfo        <<"text"<<Log::endl;
logWarningOnce <<"text"<<Log::endl;

// Printed/logged on every process
logWarning     <<"text"<<Log::endl;
logError       <<"text"<<Log::endl;
```

Numbers and times can be formatted with GROOPS's `%` operator, declared in `base/format.h`:

```cpp
std::string operator%(Double x, const std::string &format);
```

Example usage:
```cpp
17.3 % "%06.2f km"s;  // -> 017.30 km
51544.5 % "%D_T%T"s;  // -> 2000-01-01_T12-00-00
```
Details are also described in the user documentation
([Text parser](https://groops-devs.github.io/groops/html/general.parser.html#text)).

Please avoid standard C++ iostream manipulators (`std::setprecision`, `std::setw`, etc.).

### 4. GROOPS File Formats: Instrument Files

Time-series satellite/sensor data (such as orbits, star camera attitudes, accelerometers, or GNSS observations)
is typically organized into **arcs** and stored using `InstrumentFile`.

A common pattern when reading synchronized instrument data across arcs looks like this:

```cpp
  InstrumentFile orbitFile(fileNameOrbit);
  InstrumentFile starCameraFile(fileNameStarCamera);
  InstrumentFile::checkArcCount({orbitFile, starCameraFile});

  for(UInt arcNo=0; arcNo<orbitFile.arcCount(); arcNo++)
  {
    OrbitArc      orbit      = orbitFile.readArc(arcNo);
    StarCameraArc starCamera = starCameraFile.readArc(arcNo);
    Arc::checkSynchronized({orbit, starCamera});

    for(UInt i=0; i<orbit.size(); i++)
    {
      orbit.at(i).time;
      orbit.at(i).position;
      starCamera.at(i).rotary;
    }
  }
```

Concatenate the complete file into one arc:
```cpp
  OrbitArc orbit = InstrumentFile::read(fileNameOrbit);
```

#### Instrument Files and Matrix Files

- `InstrumentFile::read()`: a matrix file is allowed as one single arc. The first column must contain times [MJD].
  - Without any extra column, the instrument type is `INSTRUMENTTIME`,
  - with one additional column, the type is `MISCVALUE`,
  - and for more columns, the type `MISCVALUES` is used.

- `readFileMatrix()`: an instrument file is also allowed.
  The first column is the time [MJD]; the other columns depend on the instrument type.

Usage:

```cpp
  OrbitArc orbit = InstrumentFile::read(fileNameOrbit);

  std::vector<Time> times = orbit.times();
  Matrix A = orbit.matrix();   // first column is MJD

  Arc arc1 = Arc(A);           // Type: MISCVALUE or MISCVALUES
  Arc arc2 = Arc(times, A);    // precise times instead of using first column
  Arc arc3 = Arc(times, A, Epoch::ORBIT);
```

---

## Code Style & Naming Conventions

Consistent formatting and naming keep the GROOPS codebase readable, predictable, and easy to navigate across hundreds of programs and classes.

### Formatting & Layout

- Use 2 spaces per indentation level; do not use tab characters.

- Place opening and closing braces on their own lines (Allman style), aligned with the controlling statement:
  ```cpp
  if(condition)
  {
    doSomething();
  }
  else
  {
    doSomethingElse();
  }
  ```

- Omit the space between `if`, `for`, `while`, or `switch` and the opening parenthesis.

- Pointers & References: Attach `*` and `&` to the variable/parameter name rather than the type (`const std::string &name`, `OrbitArc *arc`).

### Naming Conventions

| Construct | Convention | Examples |
| :--- | :--- | :--- |
| **Classes, Types, Namespaces** | `PascalCase`       | `InstrumentFile`, `OrbitArc`, `StarCameraArc` |
| **Functions, Methods**         | `camelCase`        | `readArc()`, `checkSynchronized()`, `myRank()` |
| **Variables**                  | `camelCase`        | `arcNo`, `fileNameOrbit`, `process` |
| **Constants, Enum Values**     | `UPPER_SNAKE_CASE` | `LIGHT_VELOCITY`, `PI`, `TRUE`, `FALSE` |

### GROOPS Types & Standard Idioms

Prefer GROOPS's core typedefs and helpers over raw C++ primitives or standard-library workarounds so behavior remains consistent across platforms and MPI builds:

- Numeric & Boolean Types: Use `UInt`, `Int`, `Double`, `LongDouble`, and `Bool` (`TRUE` / `FALSE`) instead of raw `int`, `unsigned int`, `double`, or `bool`.

- Logging & Errors: Use `logStatus`, `logInfo`, `logWarning`, and `logError` instead of `std::cout` / `std::cerr`, and throw `Exception(...)` for runtime errors.

- String & Number Formatting: Use GROOPS's `%` formatting operator (`value%"%8.3f"s`) rather than `std::stringstream` with `<iomanip>` manipulators.
