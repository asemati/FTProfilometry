# FTProfilometry
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24716355.svg)](https://doi.org/10.5281/zenodo.24716355)

FTProfilometry provides `FtpSolver`, a MATLAB class that reconstructs
surface elevation fields from sequences of fringe-pattern images using
**Fourier Transform Profilometry (FTP)**. It is optimized for long
time-resolved recordings and can process frames in parallel while streaming
results to disk.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/Workflow_dark.jpg">
  <source media="(prefers-color-scheme: light)" srcset="assets/Workflow_light.jpg">
  <img alt="FtpSolver pipeline" src="assets/Workflow_light.jpg">
</picture>

## Features
- **Two demodulation methods:** standard Fourier-transform demodulation and
  continuous wavelet demodulation.
- **Two phase-to-height calibration models:** Takeda's model (`takeda`) and a pixel-wise polynomial fit (`polynomial`).
- **Two phase-correction strategies:** spatial and temporal, for handling uncertainty in the absolute phase. 
- **Multiple input formats:** standard image formats (`.png`, `.tiff`, `.bmp`, `.jpg`), plus Phantom `.cine` and LaVision DaVis `.set` and `.im7`.
- **Camera calibration support**: reads pinhole and polynomial calibrations from LaVision DaVis (`.xml`), and pinhole calibrations made in MATLAB or OpenCV (`.mat`), for image rectification and mapping to world coordinates.
- **Parallax correction**: corrects the height field so that each grid point holds the surface height at that point, not at the point displaced by the camera's slanted line of sight.
- **Automatic phase fault detection**: detects residues in the phase (usually from steep gradients or debris on the surface), unwraps around them so their errors do not propagate, and records the affected regions per timestep in `diagnostics.flaggedRegions`. 
- **Visualization and export:** animate the surface or phase, export videos, and save result fields in HDF5 format.


## Requirements

- MATLAB R2024b or newer
- Image Processing Toolbox
- Computer Vision Toolbox
- Parallel Computing Toolbox (optional)

### Third-party dependencies

- [**LaVision readimx library**](https://www.lavision.de/en/downloads/software/matlab_add_ons.php), required only if reading directly from DaVis ``.im7`` or ``.set`` files.

## Installation

```matlab
gitclone('https://github.com/asemati/FTProfilometry')
addpath(genpath('path/to/FTProfilometry'));
```
The `readimx` library must also be added to the MATLAB path if required.

For Phantom `.cine` files, the reader uses the MEX file `unpackCinePixels`. The repository includes a compiled version for Windows only. On Linux or macOS, compile it with `mex unpackCinePixels.c`. If the MEX file is not on MATLAB's path, `readCine` falls back to slower MATLAB code.

## Quick start

```matlab
demoCase = FtpSolver("demoCase", ...              % case ID must be a valid MATLAB variable name
    refPath       = "path/to/reference.tif", ...  % flat reference fringe image
    dataPath      = "path/to/data.tif", ...       % fringe image sequence
    camCalibPath  = "path/to/cam/calib.xml", ...  % camera calibration, .xml (DaVis) or .mat (MATLAB, OpenCV)
    resizeFactor  = 1, ...                        % rescale factor, between 0 and 1
    compRect      = [100 100 1000 600] ...        % computational domain (X, Y, Width, Height)
    );    

demoCase.setTimesteps(1:100);         % process frames 1 to 100
demoCase.setElevModelTakeda(cameraHeight, cameraProjectorSeparation);
demoCase.setSaveFolder("path/to/output");
demoCase.solve();                     % run the full FTP pipeline over the chosen timesteps
demoCase.animate(1:100, 10);          % animate timesteps 1–100 at 10 fps
demoCase.writeCase();
```

## Examples

The `examples` folder holds two tutorials that run on a public dataset,
[doi:10.18710/MWEHEM](https://doi.org/10.18710/MWEHEM) on DataverseNO. Each script is
meant to be run one section at a time. Set `workDir` at the top to the folder holding
the downloaded data.

- **`VortexSheddingAndWaves.m`** processes a 600-frame recording of waves
  interacting with the wake of a cylinder. It walks through most of the
  solver's features, including unwrapping and fault detection, phase
  correction, parallax correction, parallel runs and streaming, saving,
  and reading the results back.
- **`CalibrationTutorial.m`** builds the phase-to-height calibration from images of a
  flat plane at twelve known heights, fits both Takeda's model and the polynomial
  model, and compares them.

The camera calibration and the phase-to-height calibration used by the vortex tutorial
are included in `sampleData`, and so the vortex tutorial can be run without
doing the calibration tutorial first.

## Typical workflow

1. Construct the solver with a reference image, a data sequence, and geometry/scaling
   parameters.
2. Define the computational domain with `drawCompDomain()` to restrict processing to the region of interest.
3. (Optional) Calibrate the phase-to-height model.
4. Call `solve()` to demodulate, unwrap, phase-correct, and convert to height
   for every frame.
5. Inspect and export using `animate()` and `writeCase()`.

## Resolution

Two factors control resolution independently. `resizeFactor` (default `1`) rescales the raw images
before they are demodulated and so governs the cost of the computation, while
`resizeFactorOutput` (default `0.5`) rescales the unwrapped phase before it is stored
and so governs the size of everything that comes out of a run: the surface and phase
stacks and the coordinate meshes. A 1000×600 computational
domain therefore produces output arrays slightly under 500×300 at the default setting. Call `setGeometry(resizeFactorOutput=1)` to keep the full grid.

## Camera calibration

The camera calibration is given to the constructor as `camCalibPath`. Two file types are accepted:

| File   | Source                 | Camera models        |
|--------|------------------------|----------------------|
| `.mat` | MATLAB, OpenCV or other| Pinhole              |
| `.xml` | LaVision DaVis         | Pinhole, polynomial  |

If you have no camera calibration, give the image scale with `mmPerPixel` instead.

### Pinhole calibration in a `.mat` file

The file must hold two variables with exactly these names:

| Variable     | Type               | Contents                                                        |
|--------------|--------------------|-----------------------------------------------------------------|
| `intrinsics` | `cameraIntrinsics` | Focal length, principal point, lens distortion and image size.  |
| `extrinsics` | `rigidtform3d`     | Transformation from world to camera coordinates, in mm.         |

The solver takes the world plane Z = 0 as the undisturbed surface. The extrinsics must therefore come from an image of the calibration target lying in the plane of that surface. `ImageSize` in the intrinsics must match the raw camera images.

Checkerboard coordinates usually have x to the right and y down, which makes z point away from the camera. The world coordinates are still correct in that case, but the rectified images are mirrored. The examples below change the sign of y to avoid this.

**From MATLAB**, with `cameraParams` from the Camera Calibrator app or `estimateCameraParameters`:

```matlab
squareSize = 10;    % checkerboard square size in mm
img = imread("path/to/target_on_surface.tif");

intrinsics = cameraParams.Intrinsics;
[imagePoints, boardSize] = detectCheckerboardPoints(img);
worldPoints = generateCheckerboardPoints(boardSize, squareSize);
worldPoints(:,2) = -worldPoints(:,2);       % y up, z towards the camera

extrinsics = estimateExtrinsics(undistortPoints(imagePoints, intrinsics), ...
                                worldPoints, intrinsics);
save("cameraCalibration.mat", "intrinsics", "extrinsics")
```

**From OpenCV**, export the results of `calibrateCamera` and `solvePnP` from Python. The object points given to `solvePnP` should be in mm, with the sign of y changed as above:

```python
from scipy.io import savemat
savemat("opencvCalibration.mat", {"K": K, "dist": dist, "rvec": rvec, "tvec": tvec})
```

Then convert them in MATLAB:

```matlab
cv = load("opencvCalibration.mat");
imageSize = [2304 2640];                    % rows, columns

% also converts the principal point from zero-based to one-based pixels
intrinsics = cameraIntrinsicsFromOpenCV(cv.K, cv.dist, imageSize);
extrinsics = rigidtform3d(rotvec2mat3d(cv.rvec), cv.tvec);
save("cameraCalibration.mat", "intrinsics", "extrinsics")
```

`dist` should hold the five coefficients `(k1, k2, p1, p2, k3)` that `calibrateCamera` returns by default. OpenCV's fisheye and rational distortion models are not supported.

## Phase-to-height calibration

The phase-to-height conversion uses one of two models:

| Model         | Method                              | Set up via                          |
|---------------|-------------------------------------|-------------------------------------|
| `takeda`      | Analytical                          | `demoCase.setElevModelTakeda(L, d)`          |
| `polynomial`  | Pixel-wise polynomial fit           | `demoCase.setElevModelPoly(filepath)` |

The calibration is built from a stack of reference planes at known heights (`heightVec`) and **requires the solver to be run at full resolution**
(`resizeFactor = 1`, `resizeFactorOutput = 1`). Run `prepForCalibration()` before `solve()` to set these parameters automatically. Calibration coefficients can be saved and loaded with `writePolyCalibration()` and `setElevModelPoly()`.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/profilometryCalibration_dark.gif">
    <source media="(prefers-color-scheme: light)" srcset="assets/profilometryCalibration_light.gif">
    <img alt="Fringe pattern on a plane moved through known heights" src="assets/profilometryCalibration_light.gif" width="350">
  </picture>
</p>

## Key methods

| Method                                | Purpose                                             |
|---------------------------------------|-----------------------------------------------------|
| `drawCompDomain`                      | Interactively define the computational domain.        |
| `calibrateTakeda` / `calibratePoly`   | Calibrate the phase-to-height model.                  |
| `setTimesteps`                        | Choose the frames to process, e.g. `1:2:100`. `setSolveRange(first, last)` selects a contiguous range.|
| `showTrackedPeaks`                    | Show the peaks tracked by the spatial phase correction.|
| `enableStreaming`                     | Keep at most `bufferLength` frames in memory and stream the results to disk during the run.|
| `setParallel`                         | Process frames in parallel.                           |
| `testFaultDetection`                  | Preview fault detection on selected frames.           |
| `solve`                               | Run the full processing pipeline.                     |
| `animate`                             | Visualize the reconstructed surface / phase.          |
| `exportVideo`                         | Export a video of the surface / phase.                |
| `writeCase`                           | Save results to HDF5 and `.mat` files.                |
| `readData`                            | Read surface elevation / phase data from `.h5` result files.|


## Output format

`writeCase()` writes results as HDF5 (`*_elevation.h5` and `*_phase.h5`) files.
Use the helper function `FtpSolver.readData(filepath)` to read them back
into MATLAB:

```matlab
[elev, fullSize, timesteps] = FtpSolver.readData(filePath);               % every frame
[elev, ~, timesteps] = FtpSolver.readData(filePath, [1:50, 80, 95:100]);  % selected frames
```

The frames to read can be any ascending list, counted from 1 at the start of
the file. If timesteps `501:2:599` were solved, frame 2 of the file is timestep
503. `timesteps` holds the timestep of each frame in `elev`, and `fullSize` is
the size of the whole array in the file. Outside MATLAB, the timesteps can be
read from the `/timesteps` dataset in each file. The mean and standard deviation
of each field are stored as attributes.

The class object itself, minus the surface and phase data, is written to a
`.mat` file. Coordinate arrays and diagnostics are written to separate `.mat`
files and a log file is produced which contains the settings used by the
solver.

## Citation
This implementation is based on the FTP method described in:
> Semati, A., Shankaran, A., Smeltzer, B.K., Æsøy, E., Hearst, R.J. and Ellingsen, S.A.
> *Simultaneous free-surface profilometry and subsurface velocimetry with fringe projection and PIV.*
> Exp Fluids 67, 120 (2026)
> https://doi.org/10.1007/s00348-026-04242-x

## License
MIT

## Author
**Ali Semati**
