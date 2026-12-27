# Changelog

All notable changes to GROOPS are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [main]

### Added
- GUI:     additional add variable: read variables from external config file.
- GUI:     Auto-complete Variables.
- GUI:     placeholder %n for number of parallel processes in execute commands.
- Program: Accelerometer2GraceL1b.
- Program: Orbit2GraceL1b.
- Program: SatelliteTracking2GraceL1b.
- Program: StarCamera2GraceL1b.
- Class:   ParameterSelector: group.
- Class:   Border: SatelliteVisibility.
- Option:  config: option to add current git hash to groops.xsd.
- Option:  conditionStringContains/MatchPattern: supports wildcards.
- Option:  DoodsonHarmonicsCalculateAdmittance: added "useOnlyDoodsonForInterpolation".
- Library: Optionally use fast FFTW library for FFT computation.

### Changed
- GUI: Switched from Qt5 to Qt6. Many fixes and minor improvements.
- SimulateStarCameraGnss: Added new attitude modes (smoothedYawSteering3/4 for BDS).
- NetCDF: enable to read multidimensional variables to store in muliple columns.
- Changed ftp.tugraz.at/outgoing/ITSG to ftp.tugraz.at/pub/ITSG.
- ModelEquilibriumTide: Taking into account spatially varying density.
- GnssTroposphere2TropoSinex: Revised interface.
- GnssAntex2AntennaDefinition: Handling of changing antennas of a SVN.
- GnssSinexBias2SignalBias: Transform combined X signals to actually transmitted signals.
- GnssParametrizationAmbiguities: Consider more resolved ambiguities in the next processing steps.
- Gnss Observations/Residuals (InstrumentGnssReceiver): Use NaN instead of 0 for empty observations.
- GriddedData(TimeSeries)2PotentialCoefficients: Reduced memory consumption in parallel mode.
- dataVariables/statistics: ignore NaN entries.
- PotentialCoefficients2Icgem: {variables} in inputfileComment.
- GnssResiduals2(Transmitter)AccuracyDefinition: Uses now a robust, unbiaesd estimation of accuracies.

### Fixed
- ConditionFileExist: fixed bug with wildcards.
- GUI: fixed MatchCaseSensitive for schema selction.
- GUI: fixed bug when moving elements to same position.
- GNSS, WriteNormalEquations: check non-matching parameter selection.
- Instrument2AllanVariance: Fix sample counting.
- The parser was sometimes applied twice to filenames.
- Tle2Orbit: Fixed bug when first record in file is used.
- GnssParametrizationLeoDynamicOrbits: Fixed bug in parallel processing.
- Parallel: changed MPI_UNSIGNED to MPI_UNSIGNED_LONG_LONG.
- SLR: corrected sign for curved space-time correction.
- Ephemerides: fixed bug with empty origin config.
- Crd2NormalPoints: normal points after midnight are dated one day early
- SlrComModel2RangeBiasStationSatellite: corrected sign.
- Expression: fixed derivative of pow function.

## [Release 2025-11-15]

### Added
- Program:      StarCamera2Orbex (replaces GnssAttitude2Orbex).
- Program:      DoodsonHarmonicsChangePartialTides.
- Program:      Conversion: OceanTidesDTU2GriddedData.
- Program:      GnssResiduals2TransmitterAccuracyDefinition.
- Program:      SynthesisSphericalHarmonicsMatrix.
- Program:      Gravityfield2GravityVector.
- Program:      NormalsReorderAndAccumulate.
- Class:        PlotDegreeAmplitudes: degreeAmplitudesSimple.
- Class:        Loop: SortAndRemoveDuplicates of an arbitrary loop.
- Option:       GnssAntennaNormalsConstraint: gnssType selection for TEC constraint.
- Option:       PlotAxisLabeled: majorTickSpacing, minorTickSpacing, gridLineSpacing.
- Option:       GNSS/SLR: optional disabling of stations without precise apriori positions.
- Option:       condition->fileExist: minimumSize.
- Option:       GNSS->parametrizationVTEC: optional gradient estimation.
- Option:       GNSS->TransmitterGeneratorGnss: option to disable clock interpolation.
- File format:  TideGeneratingPotential includes now degree 3 tides.
- File format:  Each file is now readable/writable in JSON format as well.

### Changed
- GUI: offer links for numbers and strings of different types.
- GUI: Open multiple config files with the file selector.
- GUI: Inform about deprecated elements.
- GNSS: set margin for polynomial orbit interpolation to 1e-7 seconds.
- GNSS: simulation considers more apriori models (e.g. TEC maps).
- GNSS: Improved setup of ambiguity parameters. Considers splitted network, splitted observations (e.g. L2LG, L2WG).
- GNSS: More stable estimation of ambiguities. Faster ambiguity resolution (decorrelation step).
- GNSS: range scale due to transmitter frequency offset/clock drift.
- GNSS: apriori ionospheric map is interpolated in solar-geomagentic frame.
- IGRF: Updated International Geomagnetic Reference Field (IGRF) to 14th Generation Release
- Store more double digits in xml format.
- NormalsEliminate: regularize unused eliminated parameters.
- Sinex2StationPosition: Apply frequencies to all intervals.
- Tle2Orbit: Use closest record if multiple records for the same satellites are given.
- Loop: revised interface.
- Config: The variables groopsConfigFile and workingDir are set automatically.

### Deprecated
- GnssAttitude2Orbex: Use StarCamera2Orbex instead.
- GnssStationInfoCreate: Use PlatformCreate instead.

### Removed
- File format:  Removed deprecated GnssStationInfo (replaced by Platform).

### Fixed
- GUI: fixed Ctrl+Shift+Up/Down for variables.
- slrParametrizationRangeBiasStationSatellite: Fix station index.
- parameterNames: fixed wrong order.
- GraceAod2DoodsonHarmonics: fixed phase error.
- GnssOrbex2StarCamera: reads now free format.
- GnssNormals2Sinex: fixed parser error.
- GnssParametrizationIonosphereSTEC: constant sigmaSTEC>0 was evaluated always to one.
- ParameterVector2GnssAntennaDefinition: Sometimes the parameters were assigned incorrectly.
- GNSS: Fixed bug in preprocessing when only one phase observation is available.
- GNSS: Fixed bug in gnssParametrizationTemporalBias when reading apriori values.


## [Release 2024-06-24]

### Added
- GUI: Variables can now declared at any place in the config file (not only in the global section).
                    They have local scope within the hierarchy level.
                    Loop and conditions attributed to elements no longer need to be declared in the global section.
- SLR Processing:   New processing of SLR data with estimation of all relevant geodetic parameters.
  - Program:      SlrProcessing
  - Program:      conversion: Cpf2Orbit
  - Program:      conversion: Crd2NormalPoints
  - Program:      conversion: Cstg2NormalPoints
  - Program:      conversion: Merit2FullRate
  - Program:      conversion: Merit2NormalPoints
  - Program:      conversion: Orbit2Cpf
  - Program:      conversion: SinexEccentricties2SlrPlatform
  - Program:      conversion: SlrComModel2RangeBiasStationSatellite
  - Program:      conversion: SlrSinexDataHandling2Files
  - Class:        slrParametrization
  - Class:        slrProcessingStep
  - Class:        slrSatelliteGenerator
  - Class:        slrStationGenerator
  - Class:        In Troposphere: MendesAndPavlis
  - Instrument file format: SATELLITELASERRANGING
  - Instrument file format: METEOROLOGICAL
- Program:      eclipseFactor2GriddedData.cpp: returns a global grid with eclipse factors.
- Program:      orbit2EarhFixedOrbit: Rotate an orbit into a rotation earth fixed frame.
- Program:      GriddedDataTimeSeries2PotentialCoefficients.
- Program:      SinexMetadata2GlonassFrequencyNumber.
- Program:      SimulateStarCameraTerrasar.
- Class:        In PlatformSelector: Equipment.
- Class:        In Gravityfield/Tides/MiscAccelerations: Group.
- Option:       GnssAntennaDefinitionCreate: setZero and removeCenterMean.
- Option:       Sp3Fromat2Orbit: Write all satellites (identifier is appended to each file).
- Option:       GriddedData2PotentialCoefficients: Handle multiple input data columns at once.
- Option:       GriddedDataReduceSampling: tesseroid volume conserving for digital elevation models.
- Option:       Loop: optional condition for each loop step.
- Option:       gnssParametrizationStaticPositions: no net scale constraint.
- Option:       GnssProcessingStepResolveAmbiguities: partial ambiguity resolution with selectTransmitters/Receivers.
- Option:       GnssParametrizationCodeBiases: option to define ionosphere-free clock datum.
- Option:       GnssParametrizationIonosphereMap: option to read/write VTEC maps.
- Option:       PlatformSelector: new selection algorithm with exclude option.
- Option:       GoceXmlEggNom1b: write also linear common mode accelerations.

### Changed
- GnssAntennaDefinition2ParameterVector: with area weights.
- GnssAntex2AntennaDefinition/GnssGlonassFrequencyNumberUpdate: write Platform files instead of deprecated GnssStationInfo files.
- EarthRotation::rotaryAxis: if EOP time series is too short, use simplified equations.
- Gravityfield2Deflections: Computation based now on normal gravity.
- SimulateStarCamera: new optional nadir pointing mode.
- SimulateOrbit: Improved temporal numerical precision.
- GnssRinexNavigation2OrbitClock: add SBAS support.
- Updated documentation to explain parameter names.
- GriddedData: reworked area computations.
- IersC04IAU2000EarthOrientationParameter: works also with new file format.
- condition->fileExist: Supports now wildcards: * and ?.
- Champ2Orbit: simplified interface.

### Removed
- Program:  GnssPrn2SvnBlockVariables: This program will no longer work from the next release! See documentation for help.
- Program:  NetCdf2PotentialCoefficients: Use NetCdf2GriddedDataTimeSeries and GriddedDataTimeSeries2PotentialCoefficients instead.
- Program:  Metop2Starcamera: Use Champ2AccStar instead.

### Fixed
- GnssParametrizationStaticPositions: ignored inputfileNoNetPositions.
- SphericalHarmonicsFilter->DDK: corrected filter for level 4 onwards (Compatible with ICGEM definition).
- ObservationDeflections: fixed index bug.
- NormalEquationFile: corrected contribution computation.
- NetCdf: in some cases the data has been swapped.
- GnssRinexNavigation2OrbitClock: reimplementation of source code.


## [Release 2023-08-25]

### Added
- Program: FileMove.
- Program: FileTextCreate.
- Program: InstrumentRemoveEpochsThruster.
- Program: InstrumentApplyTimeOffset.
- Program: InstrumentAccelerometerEstimateParameters (replaces InstrumentAccelerometerEstimateBiasScale).
- Program: GraceOrbit2TransplantTimeOffset.
- Program: GraceThrusterResponse2Accelerometer.
- Program: GnssReceiver2RinexObservation.
- Program: Sinex2StationPositions: replaces Sinex2StationPosition and Sinex2StationPostSeismicDeformation.
- Program: ObservationEquations2Files.
- Program: Variational2OrbitAndStarCamera (renamed Variational2Orbit): added possibility to also extract Earth rotation.
- Program: PlatformCreate: replaces gnssStationInfoCreate.
- Program: Tle2Orbit: Orbit from Two Line Elements (TLE).
- Program: GriddedData2NetCdf, GriddedDataTimeSeries2NetCdf (replaces GridRectangular2NectCdf).
- Program: NetCdf2GriddedData, NetCdf2GriddedDataTimeSeries (replaces NectCdf2DridRectangular).
- Program: DoodsonAdmittance2SupplementaryFiles: for publication of ocean tide models.
- Program: Gravityfield2TrendPotentialCoefficients: Estimate trend, annual, ...
- Class:   In Loop: DirectoryListing.
- Class:   In Loop: FileLines.
- Class:   In InstrumentResample/interpolatorTimeSeries: FillGapsLeastSquaresPolynomialFit.
- Class:   In MiscAccelerations: AtmosphericDragFromDensityFile.
- Class:   In MiscAccelerations: RadiationPressure, replaces SolarRadiatinPressure, Albedo
- Class:   In Loop: PlatformEquipment (replaces FileGnssStationInfo).

### Changed
- Reworked of GRACE-(FO) L1A conversion.
- GnssReceiver: Improved preprocessing (initial clock and cycleslip detection).
- GnssParametrizationStaticPositions: better selection of noNet stations.
- GnssParametrizationLeoDynamicOrbits: handling of mutliple arcs.
- GnssRinexNavigation2OrbitClock: works also for glonass.
- PlotMisc: set minimum size of points in legend to 3p.
- Preparation to replace GnssStationInfo file format by the more general Platform file format.
- Text parser: new {text/regex/replace}.
- GUI: added new multi-line comment elements, revised code.

### Deprecated
- GridRectangular2NetCdf: Use GriddedData2NetCdf or GriddedDataTimeSeries2NetCdf instead.
- NetCdf2GridRectangular: Use NetCdf2GriddedData or NetCdf2GriddedDataTimeSeries instead.
- NetCdf2PotentialCoefficients: Use NetCdf2GriddedDataTimeSeries and GriddedDataTimeSeries2PotentialCoefficients instead.
- Sinex2StationPosition: Use Sinex2StationPositions instead.
- Sinex2StationPostSeismicDeformation: Use Sinex2StationPositions instead.
- MiscAccelerations:solarRadiationPressure: Use radiationPressure instead.
- MiscAccelerations:albedo: Use radiationPressure instead.
- Loop:fileGnssStationInfo -> Loop:platformEquipment

### Fixed
- Gravityfield2Deflections: fixed initialization bug.
- GnssRinexNavigation2OrbitClock: updated to be usable for rinex4 and fixes for rinex3.
- Plot: various fixes for GMT Versions >6.1.
- GriddedData: unwrap longitude before computing area elements.
- InstrumentResample/polynomial: corrected interpolation vs. extrapolation.
- GnssResiduals2Skyplot: consider also the PRN in type.
- GssProcessingStepDisableTransmitterShadowEpochs.
- Sinex2StationPositions: Correct sign for approx. positions.


## [Release 2022-07-28]

### Added
- Programs:     GriddedData2GriddedDataTimeSeries and GriddedDataTimeSeries2GriddedData.
- Programs:     MagneticField2GriddedData and Orbit2MagneticField.
- Class:        In MiscAccelerations: FromParametrization
- Option:       GnssAntennaDefinitionCreate: rename antennas.
- Option:       gnssReceiverGeneratorStationNetwork: inputfileClock.
- Option:       gnssReceiverGenerator: print preprocessing infos.
- Option:       GroupPrograms: silently and additional outputfileLog.
- Option:       MatrixGenerator->NormalsFile: observationCount.

### Changed
- File GriddedDataTimeSeries: includes now the last epoch; interval [...] instead of [...).
- File TimeSplinesGravityfield: includes now the last epoch; interval [...] instead of [...).
- GnssAttitude2Orbex: can now handle different sampling per satellite.
- GnssRinexNavigation2OrbitClock/RinexObservation2GnssReceiver: Added basic support for RINEX v4.00.
- gnssParametrization*DynamicOrbits: integration starts and ends with first/last valid epoch.
- GnssLowEarthOrbiter: createTracks() before removing outlier epochs leads to less track splits.
- GUI: Added 'Open Documentation' to the context menu.

### Removed
- Removed inputfileGlobal option in config files.

### Fixed
- instrument files: empty files are now compatible to other instrument types.
- gnssProcessingStep: uninitialized normalEquationInfo.
- gnssProcessingStep: wrong counting of observations.
- gnssProcessingStepForEachReceiverSeparately: variableReceiver was not set.
- gnssProcessingStepResolveAmbiguities: for writing empty ambiguity file.
- gnssParametrizationClocksModel: Fixed zero mean constraint.
- gnssParametrizationLeoDynamicOrbits: in parallel excecution.
- gnssParametrizationKinematicPositions: in parallel excecution.
- gnssTransmitter: noAntennaPatternFound->ignoreObservation not working correctly.
- gnssReceiver: Simulating GLONASS ambiguities now correctly considers frequency channel.
- sp3Format2Orbit: no/invalid orbit positions/velocities are now excluded.
- Conversion of GRACE L1B/L1A data: revised source code.
- loopFileAscii: Fixed uninitialized variable that could lead to the loop ending prematurely.
- GnssAntex2AntennaDefinition: Fixed handling of frequency RMS blocks.


## [Release 2021-09-06]

### Added
- Program:      InstrumentAccelerometer2ThermosphericDensity: Estimate neutral density from accelerometer data.
- Class:        In Thermosphere: new model nrlmsis2
- Class:        In Condition: Matrix to evaluate matrix elements.
- Class:        In PlotMapProjection: added Mollweide map projection.

### Changed
- Interface: Complete redesign of GnssProcessing to make usage a little bit easier and more flexible.
    - Direct use of orbits without integrating variational equations in case of fixed transmitters (e.g., PPP).
    - New class to add flexible parametrizations to the normal equation system.
    - New class to select transmitters/receivers for each parametrization.
    - Unified all transmitter classes into single class and merged all transmitter data and metadata into one folder at https://ftp.tugraz.at/pub/ITSG/groops/data/gnss/.
    - Example scenarios with config files at https://ftp.tugraz.at/pub/ITSG/groops/scenario/.
    - Updated and expanded documentation and cookbooks to reflect all GNSS-related changes.
- Expression parser: constants are now defined with brackets, e.g pi().
- Additional constants in the mathematical parser like speed of light c().

### Fixed
- FileSatelliteModel: removed if-statement for shaded plates, not necessary when applying the algorithm following Sentman 1961


## [Release 2021-02-02]

### Added
- Program:      GnssAttitudeInfoCreate: Creates attitude info file used by SimulateStarCameraGnss.
- Program:      PreprocessingDualSst: Analyze GRACE-FO KBR and LRI together.
- Class:        In Observation: DualSstVariational to use GRACE-FO KBR and LRI together.
- Class:        In ParametrizationGravity: LinearTransformation: Gravity field parametrization based on the linear transformation of another parametrizationGravity.
- Option:       LoopPrograms: processCountPerIteration (when running the loop on multiple processes), parallelLog (output to screen/log files from all processes).
- Option:       IfPrograms: elsePrograms (executed if condition evaluates to false).
- Option:       GroupPrograms: catchErrors (prevents program termination on error and optionally runs additional programs, i.e. try-catch).

### Changed
- Interface: GnssProcessing, GnssSimulateReceiver: Removed intervals (use program within LoopPrograms instead).
- Interface: SimulateStarCameraGnss: Full reimplementation with interface change.
             Added support for all known attitude modes used by GPS, GLONASS, Galileo, BeiDou, and QZSS. Now requires GnssAttitudeInfo file.
- Interface: Renamed program KalmanStaticTemporalNormals to NormalsBuildShortTimeStaticLongTime.
- Gnss: Updated BeiDou signal definition according to RINEX 3.05 and added support for BeiDou composite types.
- Sp3Format2Orbit: Added support for SP3d format.
- LoopPrograms: continueAfterError now works in parallel execution.
- Improved CMake installation process (see updated INSTALL.md). Now supports parallel compilation and install target.

### Fixed
- Orbit2Kepler: Fixed angular output values (DEG2RAD -> RAD2DEG).
- GnssClockRinex2InstrumentClock: 9-character identifier field width is now used starting from v3.04, not (incorrectly) from v3.00.
- SphericalHarmonicsFilterMatrix: Input coefficient vector is now sorted correctly into filter matrix numbering.
- MatrixDistributed: choleskyInverse(): Fixed a bug with sparse matrices.
- Rectangular grids with one row or column (i.e. parallels or meridians) are now handled correctly.
- InstrumentEstimateEmpiricalCovariance: Computation of autocovariance now works as expected.
- Parallel: Multiple bugfixes and improvements for better support of different MPI implementations.


## [Release 2020-11-12]

### Added
- Initial release
