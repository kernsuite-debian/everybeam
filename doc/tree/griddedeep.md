# Gridded EEP element response model

## Using the gridded EEP element response model

EveryBeam has an element response model that uses station averaged EEP
data in a specific regular grid of directions.
You have to use "gridded_eep" as element_response_model value when loading or
creating a telescope, or when creating an element response model directly.

EveryBeam needs to know the location of an HDF5 data file with the gridded
EEP values. For OSKAR telescopes, the default setting is using
"oskar_eep_grid.h5" in the standard EveryBeam data directory, which
can be set using the EVERYBEAM_DATADIR environment variable.
In other cases, the Options.coeff_path member or a coeff_path argument has
to contain the location of the HDF5 data file.
This member or argument also allows using a different file with OSKAR telescopes.

## Linear interpolation

EveryBeam currently performs a tri-linear interpolation in the theta, phi and
frequency axes when computing gridded EEP response values. For example, if the
grid has frequency values at 1 MHz, 2 MHz and 3 MHz, and EveryBeam has to
compute a response value for 1.8 MHz, it multiplies the grid value at 1 MHz by
0.2 and the grid value at 2 MHz by 0.8 and sums those values. The linear
interpolation for theta and phi works similarly.

EveryBeam will raise an exception if a theta, phi or frequency value is out of
range. In the above example, frequency values below 1 Mhz or above 3 MHz would
trigger an exception.

## HDF5 data format

The HDF5 file with the gridded EEP data should have the following format:

- "averageEEP": Top level group.
  - "Freq": One-dimensional dataset with the frequency values in Hz.
  - "Phi": One-dimensional dataset with the phi values in radians, between
    0 and 2*pi.
  - "Theta": One-dimensional dataset with the theta values in radians, between
    0 and pi.
  - "averageEEP": Five-dimensional dataset with the EEP values.
    The dimensions are: Phi x Theta x Freq x Correlation x Complex.
    - "Phi", "Theta" and "Freq" should have the same size as the corresponding
      one-dimensional data sets.
    - "Correlation" always has size 4, since response values have 4 correlations.
    - "Complex" always has size 2, since response values are complex numbers,
      with a real and imaginary part.

Note: For the three one-dimensional datasets, EveryBeam also accepts
two-dimensional N-by-1 or 1-by-N datasets.
