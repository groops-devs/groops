![GROOPS Logo](docs/html/static/groops_banner.png)

The **Gravity Recovery Object Oriented Programming System (GROOPS)** is a software
toolkit written in C++ that enables users to perform core geodetic tasks. Key features
include gravity field recovery from satellite and terrestrial data, determination of
satellite orbits from Global Navigation Satellite System (GNSS) measurements, and
processing of GNSS constellations and ground station networks.

Most tasks and algorithms are optionally parallelized through the Message Passing
Interface (MPI), enabling a smooth transition from single-CPU desktop computers to large
distributed computing environments for resource-intensive tasks.

For intuitive setup of complex workflows, GROOPS includes a graphical user interface
(GUI) where configuration files can be created and edited.

- [Citing GROOPS](#citing-groops)
- [Installation](#installation)
- [Working with GROOPS](#working-with-groops) with the [Documentation](https://groops-devs.github.io/groops/html/index.html)
- [Contributing](#contributing)
- [License](#license)
- [Contributors](#contributors)

## Citing GROOPS

If you use data sets computed with GROOPS in a publication or publish the data itself, please cite our [reference paper](https://doi.org/10.1016/j.cageo.2021.104864):

> Mayer-Guerr, T., Behzadpour, S., Eicker, A., Ellmer, M., Koch, B., Krauss, S., Pock, C., Rieser, D., Strasser, S., Suesser-Rechberger, B., Zehentner, N., & Kvas, A. (2021). GROOPS: A software toolkit for gravity field recovery and GNSS processing. *Computers & Geosciences*, 104864. https://doi.org/10.1016/j.cageo.2021.104864

## Installation

GROOPS is written in C++ and contains some legacy Fortran code.
The graphical user interface (GUI) is also written in C++ and depends on the Qt toolkit.

Detailed step-by-step instructions for Microsoft Windows, Linux, and macOS
can be found in the [Installation Guide](INSTALL.md).

## Working with GROOPS

After a successful installation, our user [Documentation](https://groops-devs.github.io/groops/html/index.html)
is the best place to get familiar with the features and workflows of GROOPS.

GROOPS depends on data files such as Earth rotation parameters, Love numbers, and wavelet coefficients.
A regularly updated initial data set is available on [our FTP server](https://ftp.tugraz.at/pub/ITSG/groops/),
either as a directory tree or as a single [zip archive](https://ftp.tugraz.at/pub/ITSG/groops/data.zip).

## Contributing

We welcome all contributions, including improving documentation, reporting or fixing
bugs, implementing new features, and answering questions from users in
[GitHub Discussions](https://github.com/groops-devs/groops/discussions).

Please see [CONTRIBUTING.md](CONTRIBUTING.md) for guidelines on reporting issues,
proposing features, and submitting pull requests.

To get familiar with the GROOPS source code, see [DEVELOPING.md](DEVELOPING.md).

## License

GROOPS is licensed under the GNU General Public License v3.0, as found in the [LICENSE](LICENSE) file.
This license applies to all files in the repository unless otherwise indicated.

Information about bundled external source code licensed under different terms can be found
in [`source/external/README.md`](source/external/README.md).


## Contributors

Parts of GROOPS originate from developments in the Astronomical, Physical and
Mathematical Geodesy Group at the University of Bonn, Germany.
Since 2010, it has been developed and maintained at Graz University of Technology, Austria.

Here is a list of current and past contributors:

[Torsten Mayer-Guerr](https://github.com/tmayerguerr), Annette Eicker, Daniel Rieser, Norbert Zehentner,
Christian Pock, [Matthias Ellmer](https://github.com/x49), Beate Koch,
[Andreas Kvas](https://github.com/akvas), Saniya Behzadpour, [Sebastian Strasser](https://github.com/sestras),
Sandro Krauss, Barbara Suesser-Rechberger, [Patrick Dumitraschkewitz](https://github.com/zhedumi),
Felix Oehlinger, [Andreas Strasser](https://github.com/ajs8041), and [Valerin Stokanic](https://github.com/ValerinTUG).
