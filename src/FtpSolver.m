classdef FtpSolver < handle
% FtpSolver  Fourier Transform Profilometry for time-resolved surface elevation.
%
%   Reconstructs surface elevation fields from sequences of fringe-pattern
%   images using the Fourier Transform Profilometry (FTP) method. Supports
%   both standard FT demodulation and continuous wavelet demodulation, two
%   phase-to-height calibration models, and two phase correction strategies
%   (spatial and temporal).
%
%   WORKFLOW
%     profCase = FtpSolver(caseID, ...
%                          refPath="path/to/refImage.tiff", ...
%                          dataPath="path/to/data.tiff", ...
%                          resizeFactor=0.7, ...
%                          compRect=[100 150 1500 1200], ...
%                          camCalibPath="path/to/calibration.mat" ...
%                          );
%     profCase.drawCompDomain();
%     profCase.setSaveFolder("path/to/results");
%     profCase.solve();
%     profCase.animate(1:100, framesPerSecond);
%     profCase.writeCase();
%
%   KEY METHODS
%     setTimesteps      - Choose the timesteps to process
%     solve             - Run the full processing pipeline
%     setParallel       - Process frames in parallel
%     drawCompDomain    - Interactively define the computational domain
%     calibratePoly     - Calibrate phase-to-height model
%     probe             - Extract time series at a spatial location
%     animate           - Visualize the reconstructed surface
%     setSaveFolder     - Choose where writeCase (and streamed output) writes
%     writeCase         - Save results, settings log and object
%     readData          - Read frames back from a saved result file
%
%   DEPENDENCIES
%     rectifyImagePinhole, readDavisCalibration
%     unwrap2D
%     readCine (for Phantom .cine files)
%     Davis readimx library (for .set and .im7 file formats)
%     Image Processing Toolbox
%     Computer Vision Toolbox
%
%   REFERENCE
%     Semati, A., Shankaran, A., Smeltzer, B.K. et al. Simultaneous
%     free-surface profilometry and subsurface velocimetry with fringe
%     projection and PIV. Exp Fluids 67, 120 (2026).
%
% Author: Ali Semati
% April 2024;

%------------- BEGIN CODE --------------

properties (SetAccess = private)
    caseID              % object name
    source              % data attributes
    imgData             % reference and current images
    phaseData           % computed phase
    elevData            % computed surface elevation
    fringe              % fringe pattern parameters
    demodOpts           % demodulation settings
    phaseCorrOpts       % phase correction settings and state
    procOpts            % preprocessing and pipeline settings and flags
    cameraCalib         % camera calibration data
    worldCoords         % spatial coordinates
    elevModel           % phase to elevation conversion parameters
    outputConfig        % output/save control
    diagnostics         % diagnostics of the run
end

%% ----------- Setup and calibration -----------
methods (Access = public)
    function obj = FtpSolver(caseID, opts)
    % Create a solver for one measurement case.
    %   obj = FtpSolver(caseID, refPath=..., dataPath=..., camCalibPath=...)
    %   reads the reference image and lists the frames of the dataset. It
    %   then rectifies the reference image and, unless period is given,
    %   detects the fringe period and orientation from it.
    %
    %   caseID            - name of the case, a valid MATLAB variable name.
    %                       Names the output folder and files.
    %   refPath           - reference image: the fringe pattern on a flat,
    %                       undisturbed surface. A .set or .cine file is
    %                       averaged over all its frames.
    %   dataPath          - a .set or .cine file, or any one file of an
    %                       image sequence. Every file with the same
    %                       extension in that folder is taken as a frame,
    %                       in file-name order.
    %
    %   Scale, exactly one of the two is required:
    %   camCalibPath      - camera calibration, a DaVis .xml file (pinhole or
    %                       polynomial) or a .mat file with a pinhole
    %                       calibration made in MATLAB or OpenCV (see the
    %                       camera calibration section of the README for
    %                       details). The images are rectified to a view
    %                       straight down onto the reference plane, and
    %                       coordinates are in mm.
    %   mmPerPixel        - scale of the images when there is no camera
    %                       calibration. mmPerPixel=1 gives coordinates in
    %                       pixels.
    %
    %   Geometry:
    %   compRect          - computational domain in the RAW frame,
    %                       [x y width height]. [] uses the full image.
    %   resizeFactor      - downsampling factor (between 0 and 1) applied
    %                       to the images before processing to reduce
    %                       computational cost
    %   imgRotAngle       - angle, in degrees, by which the rectified image
    %                       is turned, positive clockwise. The world
    %                       coordinates of each pixel stay correct. Pinhole
    %                       calibrations only.
    %
    %   Fringe pattern, detected from the reference image when period is
    %   not given:
    %   period            - fringe period in RAW-frame pixels
    %   normalAxis        - "X" or "Y", the image axis along which the
    %                       fringe intensity varies. Used only together
    %                       with period. Without period, both are detected
    %                       from the reference image.
    %
    %   Recordings with several cameras (DaVis):
    %   camCalibInd       - which calibration to use in an xml file that
    %                       holds several
    %   dataCamInd        - camera index to read in the .set or .im7 data
    %   refCamInd         - camera index to read in the .set or .im7 reference
    %
    %   burntPixelMask, burntPixelWeights - see setPreprocessing
    %
    %   Without refPath an empty object is returned.
        arguments
            caseID              {mustBeTextScalar}              = "default"
            opts.refPath        {mustBeTextScalar}              = ""
            opts.dataPath       {mustBeTextScalar}              = ""
            opts.mmPerPixel     (1,1) double                    = NaN
            opts.period         (1,1) double                    = NaN
            opts.normalAxis     string {mustBeMember(opts.normalAxis, ["X", "Y"])} = "X"
            opts.resizeFactor   (1,1) double {mustBePositive, mustBeLessThanOrEqual(opts.resizeFactor, 1)} = 1
            opts.compRect       double                          = []
            opts.camCalibPath   {mustBeTextScalar}              = ""
            opts.camCalibInd    (1,1) double                    = 1
            opts.dataCamInd     (1,1) {mustBeInteger}           = 1
            opts.refCamInd      (1,1) {mustBeInteger}           = 1
            opts.imgRotAngle    (1,1) double                    = 0
            opts.burntPixelMask                                 = []
            opts.burntPixelWeights (1,2) double {mustBePositive} = [1 1]
        end

        if ~isvarname(caseID)
            error("caseID must be a valid variable name.")
        end

        obj.caseID          = char(caseID);
        obj.source          = FtpSolver.defaultSource();
        obj.imgData         = FtpSolver.defaultImgData();
        obj.phaseData       = FtpSolver.defaultPhaseData();
        obj.elevData        = FtpSolver.defaultElevData();
        obj.fringe          = FtpSolver.defaultFringe();
        obj.phaseCorrOpts   = FtpSolver.defaultPhaseCorrOpts();
        obj.demodOpts       = FtpSolver.defaultDemodOpts();
        obj.procOpts        = FtpSolver.defaultProcOpts();
        obj.cameraCalib     = FtpSolver.defaultCameraCalib();
        obj.worldCoords     = FtpSolver.defaultWorldCoords();
        obj.elevModel       = FtpSolver.defaultElevModel();
        obj.outputConfig    = FtpSolver.defaultOutputConfig();
        obj.diagnostics     = FtpSolver.defaultDiagnostics();

        obj.procOpts.resizeFactor       = opts.resizeFactor;
        obj.procOpts.compRectOrg        = opts.compRect;
        obj.procOpts.imgRotAngle        = opts.imgRotAngle;
        obj.procOpts.burntPixelMask     = logical(opts.burntPixelMask);
        obj.procOpts.burntPixelWeights  = opts.burntPixelWeights;
        obj.source.dataCamInd           = opts.dataCamInd;
        obj.source.refCamInd            = opts.refCamInd;

        if opts.refPath == ""
            return   % bare construction used by loadobj()
        end

        hasScale = ~isnan(opts.mmPerPixel);
        hasCalib = strlength(opts.camCalibPath) > 0;
        if ~hasScale && ~hasCalib
            error("Give a scale: a camera calibration (camCalibPath) or " + ...
                "mmPerPixel. mmPerPixel=1 gives coordinates in pixels.")
        elseif hasScale && hasCalib
            error("Give either camCalibPath or mmPerPixel, not both. The " + ...
                "camera calibration sets its own scale.")
        end

        obj.readRefImage(opts.refPath)
        obj.initDataset(opts.dataPath)

        if ~isnan(opts.mmPerPixel)
            obj.worldCoords.scaling.X.SlopeOrg      = opts.mmPerPixel;
            obj.worldCoords.scaling.Y.SlopeOrg      = opts.mmPerPixel;
            obj.worldCoords.scaling.mmPerPixelOrg   = opts.mmPerPixel;
        end

        if strlength(opts.camCalibPath) > 0
            obj.readCameraCalibration(opts.camCalibPath, opts.camCalibInd);
            obj.checkCalibImageSize();
        end

        if ~isempty(obj.procOpts.burntPixelMask)
            obj.checkBurntPixelMask(obj.procOpts.burntPixelMask);
            obj.prepBurntPixelInterp();
        end

        obj.fringe.periodOrg = opts.period;
        obj.fringe.period = opts.period;

        obj.fringe.normalAxis = opts.normalAxis;
        if strcmpi(opts.normalAxis, 'X')
            obj.fringe.normalVec = [1, eps];
            obj.phaseCorrOpts.startEdge = "left";
        elseif strcmpi(opts.normalAxis, 'Y')
            obj.fringe.normalVec = [eps, 1];
            obj.phaseCorrOpts.startEdge = "top";
        end


        obj.rectifyRefImage();

        % auto-detect the fringe period and pattern axis when none given
        if isnan(opts.period)
            img = imcrop(obj.imgData.refRaw, obj.procOpts.compRectOrg);
            [period, normalAxis, tiltAngle, normalVec] = obj.analyzeFringe(img);
            obj.fringe.periodOrg = period;
            obj.fringe.normalAxis = normalAxis;
            obj.fringe.normalVec = normalVec;
            obj.fringe.tiltAngle = tiltAngle;
            if strcmpi(normalAxis, 'Y')
                obj.phaseCorrOpts.startEdge = "top";
            else
                obj.phaseCorrOpts.startEdge = "left";
            end
            obj.updateGeometry();
        end
        if strcmpi(obj.fringe.normalAxis, "Y")
            obj.setDemodulation(waveletAngles=-90);
        end
    end

    function setTimesteps(obj, timesteps)
    % Set the timesteps processed by solve().
    %   setTimesteps(1:2:100)
    %   setTimesteps([1:50, 80, 95:100])
    %   Call without arguments to process all available images.
    %   timesteps - unique, ascending frame indices of the dataset. The
    %               gaps can have any size, but temporal phase correction
    %               can fail if the phase changes too much from one
    %               timestep to the next.
        arguments
            obj
            timesteps (1,:) double {mustBeInteger, mustBePositive} = 1:obj.source.fullRange(2)
        end
        FtpSolver.checkTimesteps(timesteps, obj.source.fullRange(2));
        obj.procOpts.timesteps = timesteps;
    end

    function setSolveRange(obj, r1, r2)
    % Process every frame from r1 to r2. Same as setTimesteps(r1:r2).
    % Call without arguments to process all available images.
    %   Inputs:
    %           r1 - first frame
    %           r2 - last frame
        arguments
            obj
            r1 (1,1) double {mustBeInteger, mustBePositive} = obj.source.fullRange(1)
            r2 (1,1) double {mustBeInteger, mustBePositive} = obj.source.fullRange(2);
        end
        obj.setTimesteps(r1:r2);
    end

    function setGeometry(obj, opts)
    % Set the computational domain and the resize factors.
    %   setGeometry(compRect=[100 150 1500 1200], resizeFactor=0.7, ...
    %                                             resizeFactorOutput=0.5)
    %   Options not named keep their current setting.
    %   compRect            - computational domain in the RAW frame,
    %                         [x y width height]; [] uses the full image.
    %                         Restores automatic selection of the tracked
    %                         fringe peak.
    %   resizeFactor        - factor (between 0 and 1) applied to the images
    %                         before processing to reduce computational cost
    %   resizeFactorOutput  - factor (between 0 and 1) applied after the
    %                         phase is calculated to reduce storage size
        arguments
            obj
            opts.compRect            {mustBeNumeric}
            opts.resizeFactor        (1,1) double {mustBePositive, mustBeLessThanOrEqual(opts.resizeFactor, 1)}
            opts.resizeFactorOutput (1,1) double {mustBePositive, mustBeLessThanOrEqual(opts.resizeFactorOutput, 1)}
        end
        geometryChanged = false;

        if isfield(opts, 'compRect')
            if ~isempty(opts.compRect) && numel(opts.compRect) ~= 4
                error("compRect must be [x y width height], or [] for the full image.")
            end
            obj.procOpts.compRectOrg = reshape(double(opts.compRect), 1, []);
            obj.procOpts.outputRectOrg = [];
            obj.phaseCorrOpts.trackedPeakInd = [];
            geometryChanged = true;
        end
        if isfield(opts, 'resizeFactor')
            if obj.procOpts.resizeFactor ~= opts.resizeFactor
                obj.procOpts.resizeFactor = opts.resizeFactor;
                geometryChanged = true;
            end
        end
        if isfield(opts, 'resizeFactorOutput')
            if obj.procOpts.resizeFactorOutput ~= opts.resizeFactorOutput
                obj.procOpts.resizeFactorOutput = opts.resizeFactorOutput;
                geometryChanged = true;
            end
        end
        if geometryChanged
            obj.updateGeometry();
        end
    end

    function drawCompDomain(obj)
    % Define the computational domain interactively.
       % Shows the raw reference image and waits for a rectangle to be
       % drawn. The result becomes compRectOrg, the output rectangle is
       % reset to one unwrap margin inside it, and the geometry is refreshed.

        if isempty(obj.imgData.refScaled)
            error("Missing reference image.")
        end

        figure()
        tempHndl = imshow(obj.imgData.refRaw, []);

        while true
            rect = drawrectangle(tempHndl.Parent);
            if isvalid(rect)
                rect.Position = round(rect.Position);
                if ~isempty(rect.Position)
                    obj.procOpts.compRectOrg = round(rect.Position);
                    obj.procOpts.outputRectOrg = [];   % refilled by updateGeometry
                    break
                end
            else
                break
            end
        end

        if isvalid(tempHndl)
            close(tempHndl.Parent.Parent)
        end

        obj.phaseCorrOpts.trackedPeakInd = [];
        obj.updateGeometry();
    end

    function setOutputRectFromMargin(obj, offsetX, offsetY)
    % Set the output domain as an offset from the unwrap margin in RAW pixels.
        arguments
            obj
            offsetX (1,1) double {mustBeNonnegative, mustBeInteger} = 0;
            offsetY (1,1) double {mustBeNonnegative, mustBeInteger} = 0;
        end
        obj.procOpts.outputRectOrg = obj.marginOutputRect([offsetX offsetY]);
        obj.phaseCorrOpts.trackedPeakInd = [];
        obj.updateGeometry();
    end

    function setUnwrapMargin(obj, marginX, marginY)
    % Set the margins, in RAW-frame pixels, that are ignored by the unwrapping algorithm.
    %   setUnwrapMargin() restores the default, which follows the fringe
    %   period: one period along the normal axis and 0.2 periods along the
    %   other axis.
        arguments
            obj
            marginX {mustBeNumeric, mustBeScalarOrEmpty, mustBeNonnegative, mustBeInteger} = []
            marginY {mustBeNumeric, mustBeScalarOrEmpty, mustBeNonnegative, mustBeInteger} = []
        end
        if nargin == 1
            obj.procOpts.unwrapMarginOrg = [];
        elseif nargin == 3 && ~isempty(marginX) && ~isempty(marginY)
            obj.procOpts.unwrapMarginOrg = double([marginX, marginY]);
        else
            error("Give both margins, or none to restore the default.")
        end
        obj.updateGeometry();
    end

    function setPreprocessing(obj, opts)
    % Set the image preprocessing options.
    %   setPreprocessing(dcSubtraction=true, discardThreshold=2000)
    %   Options not named keep their current setting.
    %   dcSubtraction          - remove the background (DC) intensity from
    %                            each image before demodulation
    %                            (default true)
    %   refImgSmoothing        - smooth the reference image along the
    %                            fringes (default false)
    %   discardThreshold       - frames whose mean intensity inside the
    %                            computational domain exceeds this value
    %                            are stored as NaN. [] disables (default)
    %   burntPixelMask         - logical mask of burnt pixels, the size of
    %                            the raw, unrectified image. [] for none
    %   burntPixelWeights      - vector [wRow, wCol] specifying the
    %                            coupling strength between the pixels above
    %                            and below (wRow) and to the left and right
    %                            (wCol). Only their ratio matters. Weight
    %                            the direction along the fringes more
    %                            heavily, e.g. a large wRow for vertical
    %                            fringes.
    %
        arguments
            obj
            opts.dcSubtraction          (1,1) logical
            opts.refImgSmoothing        (1,1) logical
            opts.discardThreshold                       {mustBeNumeric, mustBeScalarOrEmpty}
            opts.burntPixelMask                         {mustBeNumericOrLogical}
            opts.burntPixelWeights      (1,2) double    {mustBePositive}
        end
        if isfield(opts, 'dcSubtraction')
            obj.procOpts.dcSubtraction = opts.dcSubtraction;
        end
        if isfield(opts, 'refImgSmoothing')
            obj.procOpts.refImgSmoothing = opts.refImgSmoothing;
        end
        if isfield(opts, 'discardThreshold')
            obj.procOpts.discardThreshold = double(opts.discardThreshold);
        end
        if isfield(opts, 'burntPixelMask')
            obj.checkBurntPixelMask(opts.burntPixelMask);
            obj.procOpts.burntPixelMask = logical(opts.burntPixelMask);
        end
        if isfield(opts, 'burntPixelWeights')
            obj.procOpts.burntPixelWeights = opts.burntPixelWeights;
        end

        maskChanged     = isfield(opts, 'burntPixelMask');
        weightsChanged  = isfield(opts, 'burntPixelWeights') ...
                                && ~isempty(obj.procOpts.burntPixelMask);
        if maskChanged || weightsChanged
            obj.prepBurntPixelInterp();
            if ~isempty(obj.imgData.refRaw)
                obj.readRefImage(obj.source.refPath);
                obj.rectifyRefImage();
            end
        end
    end

    function setParallaxCorrection(obj, state)
    % Switch the parallax error correction on or off (default off).

        arguments
            obj
            state (1,1) logical
        end
        obj.procOpts.parallaxCorrection = state;
        if state && ~isfield(obj.cameraCalib, 'intrinsics')
            warning("No pinhole camera calibration is loaded. Parallax error " + ...
                "correction is skipped until one is read.")
        end
    end

    function setDemodulation(obj, opts)
    % Set the demodulation method and its parameters.
    %   setDemodulation(method="fourier", filterWidthFrac=0.4, filterAspectRatio=2)
    %   setDemodulation(method="wavelet", waveletWavelengths=[10 16], ...
    %                   waveletDivisions=20, waveletAngles=0)
    %   Options not named keep their current setting.
    %   method             - "fourier" (default) or "wavelet"
    %   Fourier method:
    %   filterWidthFrac    - radius of the bandpass filter across the
    %                        fringes, as a fraction of the carrier
    %                        frequency, between 0 and 1
    %   filterAspectRatio  - radius of the bandpass filter along the
    %                        fringes divided by its radius across them.
    %                        1 gives a circular filter, values above 1 give
    %                        an ellipse stretched along the fringes
    %   Wavelet method:
    %   waveletWavelengths - [min max] fringe wavelength, in RAW-frame
    %                        pixels, spanned by the wavelet scales
    %   waveletDivisions   - number of scales between min and max
    %   waveletAngles      - wavelet orientations in degrees, mapped to
    %                        (-135, 45] for consistency with the Fourier
    %                        method
    %   waveletSigma       - width of the Morlet wavelet
    %   waveletGamma       - anisotropy of the Morlet wavelet
        arguments
            obj
            opts.method             (1,1) string {mustBeMember(opts.method, ["fourier", "wavelet"])}
            opts.filterWidthFrac    (1,1) double {mustBePositive, mustBeLessThanOrEqual(opts.filterWidthFrac, 1)}
            opts.filterAspectRatio  (1,1) double {mustBePositive}
            opts.waveletWavelengths (1,2) double {mustBePositive}
            opts.waveletDivisions   (1,1) double {mustBeInteger, mustBePositive}
            opts.waveletAngles      double {mustBeVector}
            opts.waveletSigma       (1,1) double {mustBePositive}
            opts.waveletGamma       (1,1) double {mustBePositive}
        end
        if isfield(opts, 'method')
            obj.demodOpts.method = opts.method;
        end
        if isfield(opts, 'filterWidthFrac')
            obj.demodOpts.filterWidthFrac = opts.filterWidthFrac;
        end
        if isfield(opts, 'filterAspectRatio')
            obj.demodOpts.filterAspectRatio = opts.filterAspectRatio;
        end
        if isfield(opts, 'waveletWavelengths')
            if opts.waveletWavelengths(1) > opts.waveletWavelengths(2)
                error("waveletWavelengths must be [min max].")
            end
            obj.demodOpts.waveletWavelengths = opts.waveletWavelengths;
        end
        if isfield(opts, 'waveletDivisions')
            obj.demodOpts.waveletDivisions = opts.waveletDivisions;
        end
        if isfield(opts, 'waveletAngles')
            obj.demodOpts.waveletAngles = mod(opts.waveletAngles - 45, -180) + 45;
        end
        if isfield(opts, 'waveletSigma')
            obj.demodOpts.waveletSigma = opts.waveletSigma;
        end
        if isfield(opts, 'waveletGamma')
            obj.demodOpts.waveletGamma = opts.waveletGamma;
        end

        % the wavelet scales are derived from these in updateGeometry
        if isfield(opts, 'waveletWavelengths') || isfield(opts, 'waveletDivisions')
            obj.updateGeometry();
        end
    end

    function setUnwrapping(obj, state)
        % Switch phase unwrapping on or off.
        %   On: the phase is unwrapped along dimension 1 and then along
        %   dimension 2, and the faults caused by residues are repaired in boxes
        %   around them (see unwrapAndFlag). Off: the phase stays wrapped and
        %   nothing is flagged.
        arguments
            obj
            state (1,1) logical
        end
        obj.procOpts.unwrapping = state;
    end

    function setFaultDetection(obj, opts)
    % Set how unwrapAndFlag repairs and records the faults caused by residues.
    %   setFaultDetection(flagPaddingPeriods=2)
    %   Every residue of the wrapped phase is paired with a residue of
    %   opposite charge, or with the edge of the unwrap interior, and each
    %   pair gets a residue box (see unwrapAndFlag).
    %
    %   flagPaddingPeriods - padding, in fringe periods, added around the
    %                        residue boxes for the regions recorded in
    %                        diagnostics.flaggedRegions
        arguments
            obj
            opts.flagPaddingPeriods (1,1) double {mustBeNonnegative} ...
                            = obj.procOpts.faultDetection.flagPaddingPeriods
        end

        obj.procOpts.faultDetection.flagPaddingPeriods = opts.flagPaddingPeriods;
    end

    function setPhaseCorrection(obj, opts)
    % Set how the 2*n*pi offset of each frame is fixed.
    %   setPhaseCorrection(method="spatial", trackedPeak=3)
    %   Options not named keep their current setting.
    %   method - "temporal" (default): match each frame's phase to the
    %               previous frame. Fails if the acquisition frequency is
    %               too low or the gaps between timesteps are too large. A
    %               failure at a single timestep propagates to the end.
    %            "spatial": track a fringe peak on the correction lines and
    %               compare it to the same peak in the reference image.
    %               Requires the tracked peak to remain visible throughout
    %               the recording.
    %            "none": leave the unwrapped phase as is.
    %   numSamples         - number of points (temporal) or lines (spatial)
    %                        used for the phase correction algorithm
    %
    %   Spatial method:
    %   trackedPeak        - index of the tracked fringe peak, counted from
    %                        startEdge; [] selects it automatically
    %   peakClearance      - the automatic selection picks the first peak
    %                        at least this many fringe periods inside the
    %                        output window, measured from its startEdge
    %                        side
    %   startEdge          - edge of the full image (not the computational
    %                        domain) from which the peaks are counted:
    %                        "left" or "right" when fringe.normalAxis is
    %                        "X", "top" or "bottom" when it is "Y"
    %   peakMinFrac        - minimum peak height, as a fraction of the
    %                        median intensity on the line
    %   peakProminenceFrac - minimum peak prominence, as a fraction of the
    %                        5-95 percentile intensity range on the line
    %
    %   Naming startEdge, peakClearance, peakMinFrac, numSamples or
    %   peakProminenceFrac restores automatic peak selection, unless
    %   trackedPeak is named in the same call.
        arguments
            obj
            opts.method             (1,1) string {mustBeMember(opts.method, ["spatial", "temporal", "none"])}
            opts.numSamples         (1,1) double {mustBeInteger, mustBePositive}
            opts.trackedPeak        {mustBeNumeric, mustBeScalarOrEmpty, mustBeInteger, mustBePositive}
            opts.peakClearance      (1,1) double {mustBePositive}
            opts.startEdge          (1,1) string {mustBeMember(opts.startEdge, ["left", "right", "top", "bottom"])}
            opts.peakMinFrac        (1,1) double {mustBeNonnegative}
            opts.peakProminenceFrac (1,1) double {mustBeNonnegative}
        end
        if isfield(opts, 'method')
            obj.phaseCorrOpts.method = opts.method;
        end
        if isfield(opts, 'numSamples')
            obj.phaseCorrOpts.numSamples = opts.numSamples;
            obj.placeCorrectionLines();
        end

        if isfield(opts, 'startEdge')
            if strcmpi(obj.fringe.normalAxis, 'Y')
                validEdges = ["top", "bottom"];
            else
                validEdges = ["left", "right"];
            end
            if ~any(strcmpi(opts.startEdge, validEdges))
                error("startEdge must be ""%s"" or ""%s"" when fringe.normalAxis is ""%s"".", ...
                    validEdges(1), validEdges(2), obj.fringe.normalAxis)
            end
            obj.phaseCorrOpts.startEdge = opts.startEdge;
        end
        if isfield(opts, 'peakClearance')
            obj.phaseCorrOpts.peakClearance = opts.peakClearance;
        end
        if isfield(opts, 'peakMinFrac')
            obj.phaseCorrOpts.peakMinFrac = opts.peakMinFrac;
        end
        if isfield(opts, 'peakProminenceFrac')
            obj.phaseCorrOpts.peakPromFrac = opts.peakProminenceFrac;
        end

        if isfield(opts, 'trackedPeak')
            obj.phaseCorrOpts.trackedPeakInd = double(opts.trackedPeak);
        elseif any(isfield(opts, {'startEdge', 'numSamples', 'peakClearance', ...
                                  'peakMinFrac', 'peakProminenceFrac'}))
            obj.phaseCorrOpts.trackedPeakInd = [];
        end
        obj.refreshAutoPeak();
    end

    function setElevModelTakeda(obj, L, d)
        % Select Takeda's phase-to-height model.
        %   In:  L - camera height above the reference plane (mm)
        %        d - camera-projector separation (mm)

        obj.elevModel.type = 'takeda';
        obj.elevModel.L = L;
        obj.elevModel.d = d;
    end

    function setElevModelPoly(obj, path)
        % Select a polynomial phase-to-height model and load calibration data from a .mat file.
        %   Input:
        %   path - .mat file written by writePolyCalibration()

        path = FtpSolver.absolutePath(path);
        pixelwise = true;
        if isfield(obj.elevModel, 'poly') && isfield(obj.elevModel.poly, 'pixelwise')
            pixelwise = obj.elevModel.poly.pixelwise;
        end

        obj.elevModel.type = 'polynomial';
        obj.elevModel.path = path;
        obj.elevModel.poly = load(path);
        obj.elevModel.poly.pixelwise = pixelwise;
    end

    function setPolyPixelwise(obj, state)
    % Choose pixelwise or smoothed polynomial coefficients.
    %   Input: state - true for the raw pixelwise fit, false for the
    %                  second-order surfaces fitted to the coefficient planes

        if strcmpi(obj.elevModel.type, 'polynomial') && isfield(obj.elevModel, 'poly')
            obj.elevModel.poly.pixelwise = logical(state);
        else
            warning("Polynomial model not found. Call setElevModelPoly(path) first.")
        end
    end

    function setStoredOutputs(obj, opts)
    % Choose which quantities solve() keeps in memory and writeCase() writes.
    %   setStoredOutputs(elevation=true, phase=false, images=false)
    %   Quantities not named keep their current setting.
    %   Elevation and phase are each written to their own HDF5 file.
    %   Images are kept in memory (imgData.stack) for debugging only:
    %   they are never written, and cannot be stored when streaming.
        arguments
            obj
            opts.elevation  (1,1) logical = obj.outputConfig.elevStorage
            opts.phase      (1,1) logical = obj.outputConfig.phaseStorage
            opts.images     (1,1) logical = obj.outputConfig.imageStorage
        end
        obj.outputConfig.elevStorage   = opts.elevation;
        obj.outputConfig.phaseStorage  = opts.phase;
        obj.outputConfig.imageStorage = opts.images;
    end

    function enableStreaming(obj, bufferLength)
    % Write results to disk instead of holding the whole run in memory.
    %   Holds at most bufferLength timesteps in memory. solve() creates the
    %   result files in <saveFolder>/<caseID> at the start of the run and
    %   writes each buffer to them at its frame offset as soon as it is
    %   full. Requires setSaveFolder() before solve(). Images cannot be
    %   stored.
        arguments
            obj
            bufferLength (1,1) double {mustBeInteger, mustBePositive}
        end
        obj.outputConfig.bufferLength = bufferLength;
        obj.outputConfig.streaming = true;
    end

    function disableStreaming(obj)
    % Hold the entire output in memory.
        obj.outputConfig.streaming = false;
    end

    function setSaveFolder(obj, folder)
    % Set the folder that results are saved to.
        arguments
            obj
            folder {mustBeTextScalar}
        end
        
        if ~isfolder(folder)
            mkdir(folder)
        end
        % store the absolute path
        listing = dir(folder);
        obj.outputConfig.saveFolder = string(listing(1).folder);
    end

    function setProgressReport(obj, state)
    % Switch the per-frame progress report on or off.
        arguments
            obj
            state (1,1) logical
        end
        obj.outputConfig.reportProgressEnabled = state;
    end

    function setParallel(obj, nWorkers, opts)
    % Choose how many frames are processed at the same time.
    %   setParallel(4)                    four frames at a time
    %   setParallel(4, readAhead=8)       keep up to 8 frames read ahead
    %   setParallel(0)                    one frame at a time, no workers
    %
    %   nWorkers  - number of frames processed at the same time, each on
    %               its own worker of MATLAB's background pool. The pool
    %               has one worker without a Parallel Computing Toolbox
    %               licence and one per physical core with it. A larger
    %               nWorkers is reduced to the pool size with a warning.
    %               0 processes the frames one by one without workers.
    %   readAhead - number of frames read from file and held in memory
    %               ahead of the workers. [] sets it equal to nWorkers.
        arguments
            obj
            nWorkers        (1,1) double {mustBeInteger, mustBeNonnegative}
            opts.readAhead  double {mustBeScalarOrEmpty, mustBeInteger, mustBePositive}
        end
        obj.procOpts.nWorkers = nWorkers;
        if isfield(opts, 'readAhead')
            obj.procOpts.readAhead = opts.readAhead;
        end
    end

    function prepForCalibration(obj)
    % Set properties in preparation for calibration.
        obj.setGeometry(resizeFactor=1, resizeFactorOutput=1);
        obj.setStoredOutputs(phase=true, elevation=false);
    end

    function meanAbsErr = calibrateTakeda(obj, heightVec, opts)
    % Fit L and d in Takeda's phase-to-height formula.
    %
    %   Fits the two geometric parameters of
    %   h = L*dPhi ./ (dPhi - 2*pi*f0*d),    f0 = 1/(period*mmPerPixel)
    %   to the calibration stack by weighted nonlinear least squares over
    %   the calibration region, within optional user-specified bounds. L is
    %   the camera height above the reference plane and d is the signed
    %   camera-projector separation, both in units of mm. With image axes
    %   defined pointing right and down, d is positive if the projector
    %   sits towards the positive image axis with respect to the camera.
    %   Returns the mean absolute error of each plane.
    %
    %   Options:
    %       excludeHeights - logical mask over heightVec, true = drop plane
    %       weights        - per-plane fit weights
    %       boundsL        - [min max] bounds for L
    %       boundsD        - [min max] bounds for d
    %
    %   Stores obj.elevModel.L and obj.elevModel.d and sets
    %   obj.elevModel.type = 'takeda'.
        arguments
            obj
            heightVec double            = []            % in units of mm
            opts.excludeHeights         = false(size(heightVec))
            opts.weights double         = ones(size(heightVec))
            opts.boundsL (1,2) double   = [0 Inf]
            opts.boundsD                = []
            opts.plot (1,1) logical     = true;
        end

        [phaseCrop, heightVec, weights, geom] = obj.prepareCalibrationData( ...
            heightVec, opts.excludeHeights, opts.weights);

        % carrier frequency on the reference plane (1/mm)
        f0 = 1 / (obj.fringe.period * obj.worldCoords.scaling.mmPerPixel);

        phaseVec = squeeze(mean(phaseCrop, [1, 2], 'omitmissing'));
        phaseVec = double(phaseVec(:));

        % initial guesses from the linear inverse model
        %   1/h = 1/L - (2*pi*f0*d/L) * (1/dPhi)
        Xlin = [ones(numel(phaseVec), 1), 1./phaseVec];
        ab   = (weights.*Xlin) \ (weights.*(1./heightVec));
        L0   = 1/ab(1);
        d0   = -ab(2)*L0 / (2*pi*f0);

        if isempty(opts.boundsD)
            opts.boundsD = sort([0 sign(d0)*Inf]);
        end

        % Scale of the d search: the linear-model estimate when usable,
        % otherwise a hundred times the largest calibration height
        dScale = abs(d0);
        if ~isfinite(dScale) || dScale == 0
            dScale = 100*max(abs(heightVec));
        end

        [L, d] = FtpSolver.fitTakedaModel(phaseVec, heightVec, weights, f0, ...
            opts.boundsL, opts.boundsD, dScale);

        % diagnostics
        elevCrop = FtpSolver.evalTakedaElev(double(phaseCrop), L, d, f0);

        midY = floor((size(phaseCrop, 1) + 1) / 2);
        midX = floor((size(phaseCrop, 2) + 1) / 2);
        phaseSample = squeeze(double(phaseCrop(midY, midX, :)));

        fitPhase  = linspace(min(phaseSample) - 1, max(phaseSample) + 1, 1000);
        fitHeight = FtpSolver.evalTakedaElev(fitPhase, L, d, f0);

        if opts.plot
            obj.plotCalibrationDiagnostics(phaseCrop, elevCrop, fitPhase, ...
                fitHeight, heightVec, geom.calibRect, "Takeda model", {});
        end

        fprintf("Takeda calibration: L = %.5g mm, d = %.5g mm, mean absolute error = %.3g mm\n", ...
            L, d, mean(abs(elevCrop - reshape(heightVec, 1, 1, [])), 'all', 'omitmissing'));

        errorMat = elevCrop - reshape(heightVec, 1, 1, []);
        meanAbsErr = squeeze(mean(abs(errorMat), [1 2]));
        meanAbsErr = meanAbsErr(:);

        obj.elevModel.L = L;
        obj.elevModel.d = d;
        obj.elevModel.type = 'takeda';
    end

    function meanAbsErr = calibratePoly(obj, polyOrder, heightVec, opts)
    % Fit a per-pixel polynomial phase-to-height model.
    %
    %   For every pixel in the calibration region, fits h = a0 + a1*dPhi +
    %   a2*dPhi^2 + ... + a_polyOrder*dPhi^polyOrder (a0 fitted only when
    %   constOffset = true, zero otherwise) by weighted least squares
    %   against the calibration stack in phaseData.stack. Returns the mean
    %   absolute error of each plane when pixelwise coefficients are used.
    %
    %   Stores in obj.elevModel.poly:
    %       coeffMatOrg     - pixelwise coefficients, RAW frame, NaN-padded
    %       surfaceCoeffs   - 6 x nPlanes array of second-order surface
    %                         coefficients for each plane of coeffMatOrg
        arguments
            obj
            polyOrder (1,1) double = 2
            heightVec double = []
            opts.excludeHeights = false(size(heightVec))
            opts.weights double = ones(size(heightVec))
            opts.constOffset (1,1) logical = false
            opts.plot (1,1) logical = true;
        end

        if isfield(obj.elevModel, 'path')
            obj.elevModel = rmfield(obj.elevModel, 'path');
        end

        [phaseCrop, heightVec, weights, geom] = obj.prepareCalibrationData( ...
            heightVec, opts.excludeHeights, opts.weights);

        [rows, cols, nPlanes] = size(phaseCrop);
        phaseVec  = reshape(double(phaseCrop), rows*cols, nPlanes);
        weightMat = diag(weights);
        hWeighted = weightMat * heightVec;

        nCoeff    = polyOrder + opts.constOffset;
        coeffFlat = zeros(rows*cols, nCoeff);

        for iPx = 1:rows*cols
            % Design matrix: [1 (optional), dPhi, dPhi^2, ...], one row per plane
            Amat = phaseVec(iPx, :)' .^ (1:polyOrder);        % nPlanes x polyOrder
            if opts.constOffset
                Amat = [ones(nPlanes, 1), Amat];
            end
            coeffFlat(iPx, :) = (weightMat * Amat) \ hWeighted;
        end

        coeffMat = reshape(coeffFlat, rows, cols, []);

        % Keep the coefficient stack indexed by power 0..polyOrder even when
        % no constant offset was fitted: prepend an all-zero 0th-order plane.
        if ~opts.constOffset
            coeffMat = cat(3, zeros(rows, cols), coeffMat);
        end

        % RAW frame, NaN outside the calibration region
        coeffMatOrg = NaN(geom.rawSize(1), geom.rawSize(2), size(coeffMat, 3));
        coeffMatOrg(geom.embedRows, geom.embedCols, :) = coeffMat;

        surfaceCoeffs   = FtpSolver.fitCoeffSurfaces(coeffMatOrg);
        smoothCoeffCrop = FtpSolver.evalCoeffSurfaces(surfaceCoeffs, ...
            geom.pMeshX_crop, geom.pMeshY_crop);

        % diagnostics
        elevCropSmooth = FtpSolver.evalPolyElev(phaseCrop, smoothCoeffCrop);
        midY = floor((size(phaseCrop, 1) + 1) / 2);
        midX = floor((size(phaseCrop, 2) + 1) / 2);
        phaseSample = squeeze(phaseCrop(midY, midX, :));

        fitPhase = linspace(min(phaseSample) - 1, max(phaseSample) + 1, 1000);
        fitHeightSmooth = FtpSolver.evalPolyElev(fitPhase, ...
                                        smoothCoeffCrop(midY, midX, :));

        elevCropPixelwise = FtpSolver.evalPolyElev(phaseCrop, coeffMat);
        fitHeightPixelwise = FtpSolver.evalPolyElev(fitPhase, ...
                                coeffMat(midY, midX, :));

        if opts.plot
            cLims = obj.plotCalibrationDiagnostics(phaseCrop, elevCropSmooth, ...
                fitPhase, fitHeightSmooth, heightVec, ...
                geom.calibRect, "Smoothed coefficients", {});

            obj.plotCalibrationDiagnostics(phaseCrop, elevCropPixelwise, ...
                        fitPhase, fitHeightPixelwise, heightVec, ...
                        geom.calibRect, "Pixelwise coefficients", cLims);
        end

        errorMat = elevCropPixelwise - reshape(heightVec, 1, 1, []);
        meanAbsErr = squeeze(mean(abs(errorMat), [1 2]));
        meanAbsErr = meanAbsErr(:);

        obj.elevModel.type = 'polynomial';
        obj.elevModel.poly.coeffMatOrg  = coeffMatOrg;
        obj.elevModel.poly.surfaceCoeffs = surfaceCoeffs;
        obj.elevModel.poly.pixelwise = true;
    end

    function writePolyCalibration(obj, path)
    % Save the polynomial calibration to a .mat file.
    %   Only the RAW-frame pixelwise coefficients and the coefficients of
    %   the fitted surfaces are written. 
    %   Input:  path - write path of .mat calibration file

        temp = struct;
        temp.coeffMatOrg = obj.elevModel.poly.coeffMatOrg;
        temp.surfaceCoeffs = obj.elevModel.poly.surfaceCoeffs;
        save(path, '-struct', 'temp')
        obj.elevModel.path = FtpSolver.absolutePath(path);
    end
end

%% ----------- Solve, results and saving -----------
methods (Access = public)
    function solve(obj)
    % Run the full processing pipeline over procOpts.timesteps.
       % Prepares the reference image, then for every frame: load,
       % preprocess, demodulate, unwrap, phase-correct, convert to
       % elevation and store. Frames flagged as invalid are stored as NaN.
       % With streaming on, the result files are created in the save folder
       % at the start, and each buffer is written to the result files as
       % soon as it is full.

        t0 = tic();
        fprintf("Case %s\n", obj.caseID)

        obj.prepareRun();
        obj.processFrames();
        fprintf('\nDone\n')

        obj.diagnostics.solveTime = toc(t0);
    end

    function writeCase(obj)
    % Save results, settings and the object to <saveFolder>/<caseID>.
    %   Files written:
    %     <caseID>_elevation.h5     - surface elevation (mm), if stored
    %     <caseID>_phase.h5         - phase (rad), if stored
    %     coordinateMesh.mat        - xMesh, yMesh (mm) of the result arrays
    %     <caseID>_diagnostics.mat  - timesteps solved, possible unwrapping
    %                                 faults (flagged regions, per frame)
    %                                 and frames where phase correction failed
    %     <caseID>_log.txt          - solver settings and run summary
    %     <caseID>.mat              - the FtpSolver object, without data
    %   With streaming on, the .h5 files are written during the run and are
    %   only checked here for missing frames.
        folder = obj.caseFolder();
        if ~isfolder(folder)
            mkdir(folder)
        end

        temp.(obj.caseID) = obj;
        save(fullfile(folder, obj.caseID + ".mat"), '-struct', 'temp')

        % with streaming on, the result files are written during solve()
        % and are only checked here
        % otherwise the whole run is in memory and is written now
        for quantity = obj.storedQuantities()
            if obj.outputConfig.streaming
                obj.checkResultFile(quantity);
            else
                [frames, timesteps] = obj.outputSubarray(quantity);
                if isempty(frames)
                    warning("No %s data in memory. Run solve() first.", quantity)
                    continue
                end
                obj.createResultFile(quantity, size(frames, [1 2]), timesteps);
                obj.writeFrames(quantity, frames, 1);
            end
        end

        obj.writeCoordinateMesh();
        obj.writeDiagnostics();
        obj.writeLog();
    end

    function savedObj = saveobj(obj)
        savedObj.caseID             = obj.caseID;
        savedObj.source             = obj.source;
        savedObj.imgData            = obj.defaultImgData();
        savedObj.phaseData          = obj.defaultPhaseData();
        savedObj.elevData           = obj.defaultElevData();
        savedObj.fringe             = obj.fringe;
        savedObj.phaseCorrOpts      = obj.phaseCorrOpts;
        savedObj.demodOpts          = obj.demodOpts;
        savedObj.procOpts           = obj.procOpts;
        savedObj.cameraCalib        = obj.cameraCalib;
        savedObj.worldCoords        = obj.worldCoords;
        savedObj.elevModel          = obj.elevModel;
        savedObj.outputConfig       = obj.outputConfig;
        savedObj.diagnostics        = obj.diagnostics;

        savedObj.procOpts.burntPixelStruct  = [];
        savedObj.worldCoords.mesh           = [];
        if isfield(savedObj.cameraCalib, 'mapCols')
            savedObj.cameraCalib.mapCols    = [];
            savedObj.cameraCalib.mapRows    = [];
        end
        if isfield(savedObj.elevModel, 'poly')
            savedObj.elevModel.poly.coeffMatOrg = [];
            savedObj.elevModel.poly.coeffMat    = [];
        end
    end

    function [arr, timesteps] = outputSubarray(obj, quantity, timesteps)
        % Returns the OUTPUT-frame subarray of the elevation or phase stack.
        %   When the 'timesteps' argument is not provided or is passed in
        %   as empty, this function returns results for every stored
        %   timestep. These timesteps are returned as the second output.
        arguments
            obj
            quantity  (1,1) string {mustBeMember(quantity, ["elevation", "phase"])}
            timesteps (1,:) double {mustBeInteger, mustBePositive} = []
        end

        if quantity == "elevation"
            stored = obj.elevData;
        else
            stored = obj.phaseData;
        end
        if isempty(stored.stack)
            arr = [];
            return
        end
        if isempty(timesteps)
            timesteps = stored.timesteps;
        end

        FtpSolver.checkTimesteps(timesteps, obj.source.fullRange(2));
        [inMemory, stackInds] = ismember(timesteps, stored.timesteps);
        if ~all(inMemory)
            error("Timestep %d is not in memory, which holds timesteps %s.", ...
                timesteps(find(~inMemory, 1)), FtpSolver.timestepText(stored.timesteps))
        end

        [rowInds, colInds] = obj.outputInds();
        arr = stored.stack(rowInds, colInds, stackInds);
    end

    function [xMesh, yMesh] = outputCoordinates(obj)
        % Return world coordinates of the OUTPUT domain.
        [rowInds, colInds] = obj.outputInds();
        xMesh = obj.worldCoords.mesh.x(rowInds, colInds);
        yMesh = obj.worldCoords.mesh.y(rowInds, colInds);
    end

    function tseries = probe(obj, location, opts)
    % Time series of elevation or phase at a location in world coordinates.
    %   probe([x y]) returns the elevation at the grid point nearest to
    %   (x, y). With patchSize=d it combines the grid points in a square
    %   of side d, or a circle of diameter d, centered on (x, y).
    %
    %   Examples:
    %     probe([120 45])
    %     probe([120 45], patchSize=5, shape="circle", operation="max")
    %     probe([120 45], quantity="phase")
    %
    %   Inputs:
    %        location - [x y], world units (mm)
    %        Name-value options:
    %           quantity  - "elevation" (default) or "phase"
    %           patchSize - side length or diameter of the patch (mm);
    %                      0 (default) for the nearest grid point
    %           shape     - "square" (default) or "circle"
    %           operation - "mean" (default), "min" or "max" over the
    %                      patch, ignoring NaN
    %   Outputs:
    %           tseries  - (N x 1) vector, one value per stored frame
        arguments
            obj
            location       (1,2) double {mustBeFinite}
            opts.quantity  (1,1) string {mustBeMember(opts.quantity, ["elevation", "phase"])} = "elevation"
            opts.patchSize (1,1) double {mustBeNonnegative, mustBeFinite} = 0
            opts.shape     (1,1) string {mustBeMember(opts.shape, ["square", "circle"])} = "square"
            opts.operation (1,1) string {mustBeMember(opts.operation, ["mean", "min", "max"])} = "mean"
        end

        switch opts.quantity
            case "elevation"
                stack = obj.elevData.stack;
            case "phase"
                stack = obj.phaseData.stack;
        end
        if isempty(stack)
            error("No stored %s data. Call setStoredOutputs(%s=true) and run solve().", ...
                opts.quantity, opts.quantity)
        end

        meshX = obj.worldCoords.mesh.x;
        meshY = obj.worldCoords.mesh.y;
        if ~isequal(size(stack, [1 2]), size(meshX))
            error("The %s stack does not match the world-coordinate mesh.", opts.quantity)
        end

        dx = meshX - location(1);
        dy = meshY - location(2);
        % spacing between neighboring grid points
        spacing = hypot(meshX(1,2) - meshX(1,1), meshY(1,2) - meshY(1,1));
        nFrames = size(stack, 3);

        % single point: nearest grid node
        if opts.patchSize == 0
            [dist, ind] = min(hypot(dx, dy), [], 'all');
            if dist > spacing
                error("Location (%g, %g) is outside the measurement area.", ...
                    location(1), location(2))
            end
            [row, col] = ind2sub(size(meshX), ind);
            tseries = reshape(stack(row, col, :), nFrames, 1);
            return
        end

        % patch: grid points inside the square or circle around (x, y)
        halfSize = opts.patchSize / 2;
        switch opts.shape
            case "square"
                inPatch = max(abs(dx), abs(dy)) <= halfSize;
            case "circle"
                inPatch = hypot(dx, dy) <= halfSize;
        end
        if ~any(inPatch, 'all')
            error("The patch contains no grid points: it is outside the " + ...
                "measurement area or smaller than the grid spacing (%g).", spacing)
        end
        if any(inPatch([1 end], :), 'all') || any(inPatch(:, [1 end]), 'all')
            warning("The patch reaches the edge of the measurement area " + ...
                "and may be truncated.")
        end

        % one row per grid point, one column per frame
        % inPatch(:) lists the grid points in the same order, so it selects the patch rows
        vals = reshape(stack, [], nFrames);
        vals = vals(inPatch(:), :);

        switch opts.operation
            case "mean"
                tseries = mean(vals, 1, "omitnan");
            case "min"
                tseries = min(vals, [], 1, "omitnan");
            case "max"
                tseries = max(vals, [], 1, "omitnan");
        end
        tseries = tseries(:);
    end

    function refImage = getRefImage(obj)
    % Return the rectified and preprocessed reference image.
        if strlength(obj.source.refPath) > 0 && isempty(obj.imgData.refRaw)
            obj.reloadInputs();
        end
        obj.preprocessRefImage();
        refImage = obj.imgData.ref;
    end

    function imgArr = getImages(obj, timesteps)
    % Rectify, preprocess and return the image sequence as a 3D array.
        arguments
            obj
            timesteps (1,:) double {mustBeInteger, mustBePositive} = obj.procOpts.timesteps
        end
        FtpSolver.checkTimesteps(timesteps, obj.source.fullRange(2));

        Nt = numel(timesteps);
        img = FtpSolver.preprocessFrame(obj, obj.readImage(timesteps(1)));
        [Ny, Nx] = size(img);
        imgArr = zeros(Ny, Nx, Nt);
        imgArr(:,:,1) = img;

        for i = 2:Nt
            imgArr(:,:,i) = FtpSolver.preprocessFrame(obj, obj.readImage(timesteps(i)));
        end
    end

    function imgArr = getRectifiedImages(obj, timesteps)
    % Rectify and return the image sequence as a 3D array without preprocessing.
        arguments
            obj
            timesteps (1,:) double {mustBeInteger, mustBePositive} = obj.procOpts.timesteps
        end
        FtpSolver.checkTimesteps(timesteps, obj.source.fullRange(2));

        Nt = numel(timesteps);
        img = FtpSolver.rectifyFrame(obj, obj.readImage(timesteps(1)));
        [Ny, Nx] = size(img);
        imgArr = zeros(Ny, Nx, Nt);
        imgArr(:,:,1) = img;

        for i = 2:Nt
            imgArr(:,:,i) = FtpSolver.rectifyFrame(obj, obj.readImage(timesteps(i)));
        end
    end
end

methods (Access = public, Static)
    function [data, fullSize, timesteps] = readData(path, frames)
    % Read elevation or phase frames from a result file written by writeCase.
    %   data = FtpSolver.readData(path) reads every frame.
    %   data = FtpSolver.readData(path, 1:2:100) reads the given frames,
    %   counted from 1 at the start of the file. They must be unique and
    %   ascending. Called without a path, it asks for the file.
    %   Outputs:
    %       data      - [rows x cols x frames] single-precision array
    %       fullSize  - size of the whole array in the file
    %       timesteps - timestep of each frame in data
        arguments
            path    {mustBeTextScalar} = ""
            frames  (1,:) double {mustBeInteger, mustBePositive} = []
        end

        if strlength(path) == 0
            [file, folder] = uigetfile('*.h5');
            if isequal(file, 0)
                data = [];
                fullSize = [];
                timesteps = [];
                return
            end
            path = fullfile(folder, file);
        end

        info = h5info(path).Datasets;
        isTimesteps = arrayfun(@(d) d.Name == "timesteps", info);
        info = info(~isTimesteps);
        if numel(info) ~= 1
            error("readData: %s is not an FtpSolver result file " + ...
                "(expected one data array, found %d).", path, numel(info))
        end
        dataset = "/" + info.Name;
        fullSize = info.Dataspace.Size;
        fullSize(end + 1:3) = 1;

        if isempty(frames)
            frames = 1:fullSize(3);
        end
        FtpSolver.checkTimesteps(frames, fullSize(3));

        % frames after framesWritten were never filled (interrupted run)
        attrNames = string({info.Attributes.Name});
        if any(attrNames == "framesWritten")
            framesWritten = h5readatt(path, dataset, "framesWritten");
            if frames(end) > framesWritten
                warning("readData: %s holds only %d written frames; " + ...
                    "later frames read as 0.", path, framesWritten)
            end
        end

        if any(isTimesteps)
            timesteps = h5read(path, "/timesteps")';
            timesteps = timesteps(frames);
        elseif any(attrNames == "firstTimestep")
            % older result files hold consecutive timesteps and record only the first
            timesteps = h5readatt(path, dataset, "firstTimestep") + frames - 1;
        else
            timesteps = [];
        end

        gaps = diff(frames);
        stride = max([1, gaps]);
        if all(gaps == stride)
            data = h5read(path, dataset, [1 1 frames(1)], ...
                [fullSize(1:2), numel(frames)], [1 1 stride]);
        else
            % h5read takes only evenly spaced frames, so each run of
            % consecutive frames is read separately
            runStarts = [1, find(gaps > 1) + 1];
            runEnds = [runStarts(2:end) - 1, numel(frames)];
            firstValue = h5read(path, dataset, [1 1 1], [1 1 1]);   % for its class
            data = zeros([fullSize(1:2), numel(frames)], "like", firstValue);
            for i = 1:numel(runStarts)
                inds = runStarts(i):runEnds(i);
                data(:, :, inds) = h5read(path, dataset, ...
                    [1 1 frames(inds(1))], [fullSize(1:2), numel(inds)]);
            end
        end
    end

    function writeData(path, data, opts)
    % Write a numeric array of up to three dimensions to an HDF5 file.
    %   FtpSolver.writeData(path, data) creates a file holding a single
    %   dataset, which FtpSolver.readData() reads back. The array is stored
    %   in MATLAB order [row, column, frame]. row-major readers such as h5py
    %   see the dimensions reversed. A 2-D array is stored with one frame.
    %
    %   Example:
    %     FtpSolver.writeData("D:\results\waves.h5", elev, ...
    %                         attributes=struct("units", "mm", "camFPS", 250));
    %
    %   Inputs:
    %     path - file to write
    %     data - numeric array, rows x cols x frames
    %   Name-value options:
    %     dataset     - name of the dataset in the file
    %     datatype    - class stored in the file; data is converted to it
    %     chunkFrames - frames per chunk. One frame per chunk makes reading
    %                   single frames fast
    %     deflate     - gzip compression level, 0 (none) to 9
    %     attributes  - struct whose fields are written as attributes of the
    %                   dataset; values must be numeric or text
    %     overwrite   - replace an existing file instead of raising an error
        arguments
            path                {mustBeTextScalar}
            data                {mustBeNumeric, mustBeReal, mustBeNonempty}
            opts.dataset        (1,1) string = "data"
            opts.datatype       (1,1) string {mustBeMember(opts.datatype, ...
                ["double", "single", "int8", "uint8", "int16", "uint16", ...
                "int32", "uint32", "int64", "uint64"])} = class(data)
            opts.chunkFrames    (1,1) double {mustBeInteger, mustBePositive} = 1
            opts.deflate        (1,1) double {mustBeInteger, mustBeInRange(opts.deflate, 0, 9)} = 0
            opts.attributes     (1,1) struct = struct()
            opts.overwrite      (1,1) logical = false
        end

        if ndims(data) > 3
            error("writeData: data has %d dimensions. At most 3 are supported.", ndims(data))
        end

        path = string(path);
        if isfile(path)
            if ~opts.overwrite
                error("writeData: %s already exists. Pass overwrite=true to replace it.", path)
            end
            delete(path);
        end
        folder = fileparts(path);
        if strlength(folder) > 0 && ~isfolder(folder)
            mkdir(folder);
        end

        dims = size(data, 1:3);
        dataset = "/" + strip(opts.dataset, "left", "/");
        chunk = [dims(1:2), min(opts.chunkFrames, dims(3))];
        h5create(path, dataset, dims, 'Datatype', char(opts.datatype), ...
            'ChunkSize', chunk, 'Deflate', opts.deflate);
        h5write(path, dataset, cast(data, char(opts.datatype)));

        % written first, so an attribute of the same name in opts.attributes replaces it
        h5writeatt(path, dataset, "dimensionOrder", "MATLAB: [row, column, frame]. " + ...
            "Row-major readers such as h5py: [frame, column, row].");
        for name = string(fieldnames(opts.attributes))'
            h5writeatt(path, dataset, name, opts.attributes.(name));
        end
    end

    function newObj = loadobj(fileObj)
        if isstruct(fileObj)
            newObj = FtpSolver("temp");
            newObj.caseID           = fileObj.caseID;
            newObj.source           = fileObj.source;
            newObj.fringe           = fileObj.fringe;
            newObj.phaseCorrOpts    = fileObj.phaseCorrOpts;
            newObj.demodOpts        = fileObj.demodOpts;
            newObj.procOpts         = fileObj.procOpts;
            newObj.cameraCalib      = fileObj.cameraCalib;
            newObj.worldCoords      = fileObj.worldCoords;
            newObj.elevModel        = fileObj.elevModel;
            newObj.outputConfig     = fileObj.outputConfig;
            newObj.diagnostics      = fileObj.diagnostics;

            % older files hold the first and last timestep only
            if isfield(newObj.procOpts, 'solveRange')
                solveRange = newObj.procOpts.solveRange;
                newObj.procOpts = rmfield(newObj.procOpts, 'solveRange');
                newObj.procOpts.timesteps = solveRange(1):solveRange(2);
            end
            if ~isfield(newObj.diagnostics, 'timesteps')
                newObj.diagnostics.timesteps = newObj.procOpts.timesteps;
            end

            % precomputed data that saveobj leaves out
            if ~isempty(newObj.procOpts.burntPixelMask)
                newObj.prepBurntPixelInterp();
            end
            newObj.buildRectificationMap();
        else
            newObj = fileObj;
        end
    end
end

%% ----------- Visualization -----------
methods (Access = public)
    function showDomains(obj)
    % Draw the domain rectangles on the reference image.
        figure("WindowStyle","normal", 'Units', 'normalized', ...
               'Position', [0.1 0.1 0.5 0.6]);
        imHndl = imshow(obj.imgData.refRaw, []);
        obj.overlayDomainRectangles(imHndl.Parent)
    end

    function showTrackedPeaks(obj, timesteps, lineNum)
    % Diagnostic plot of phase-correction peak detection.
    %  Shows the reference line with its detected peaks and the tracked
    %  peak highlighted, then the same line in the requested images.
        arguments
            obj
            timesteps     (1,:) double {mustBeInteger, mustBePositive}
            lineNum       (1,1) double {mustBeInteger, mustBePositive} ...
                                = ceil(length(obj.phaseCorrOpts.lineInds)/2)
        end
        FtpSolver.checkTimesteps(timesteps, obj.source.fullRange(2));
        
        if lineNum > length(obj.phaseCorrOpts.lineInds)
            error("Selected line number exceeds the number of lines used " ...
                   + "by the spatial phase correction algorithm. Call " ...
                   + "setPhaseCorrection(numSamples=N) to change the " ...
                   + "number of tracked lines.")
        end

        lineInd = obj.phaseCorrOpts.lineInds(lineNum);
        [optInd, ~, refPeakLocsCell] = obj.findOptimalPeakInd(obj.phaseCorrOpts.trackedPeakInd);
        peakInd = obj.phaseCorrOpts.trackedPeakInd;

        if isempty(peakInd)
            if isnan(optInd)
                error("Cannot determine a peak to highlight: phaseCorrOpts.trackedPeakInd is " + ...
                    "empty and no eligible peak was found. Check that the reference " + ...
                    "image and fringe period are set.")
            end
            peakInd = optInd;
            fprintf("phaseCorrOpts.trackedPeakInd is empty; showing the automatic choice (%g).\n", optInd)
        end

        refPeakLocs = refPeakLocsCell{lineNum};
        if isempty(refPeakLocs) || peakInd > length(refPeakLocs)
            error("Peak %g was not detected on phase-correction line %g of the reference image.", ...
                peakInd, lineInd)
        end

        if strcmpi(obj.fringe.normalAxis, 'X')
            refLine = double(obj.imgData.refRaw(lineInd, :));
        else
            refLine = double(obj.imgData.refRaw(:, lineInd));
        end
        refPeakVals = refLine(refPeakLocs);

        % detect the same line in the requested images
        N = length(timesteps);

        currPeaksCell = cell(1, N);
        currLineCell = cell(1, N);

        for n = 1:N
            img = obj.readImage(timesteps(n));
            img = FtpSolver.rectifyFrame(obj, img);

            [peakVals, peakLocs] = FtpSolver.detectFringePeaks(obj, img, lineInd);

            if strcmpi(obj.phaseCorrOpts.startEdge, 'right') || strcmpi(obj.phaseCorrOpts.startEdge, 'bottom')
                peakLocs = flip(peakLocs);
                peakVals = flip(peakVals);
            end

            currPeaksCell{n} = [peakLocs(:), peakVals(:)];

            if strcmpi(obj.fringe.normalAxis, 'X')
                currLine = double(img(lineInd, :));
            else
                currLine = double(img(:, lineInd));
            end

            currLineCell{n} = currLine;
        end

        % plot
        figure;
        tiledlayout(3, ceil(N/3) + 1, 'TileSpacing','compact', 'Padding', 'compact')
        nexttile([3 1])
        plot(refLine)
        hold on
        scatter(refPeakLocs, 1.01*refPeakVals, 'v', 'filled')
        scatter(refPeakLocs(peakInd), 1.01*refPeakVals(peakInd), 'v', 'filled', 'MarkerFaceColor', [0.47 0.9 0.19])
        hold off
        xlabel(obj.fringe.normalAxis + " (pixels)")
        ylabel("Counts")
        if strcmpi(obj.phaseCorrOpts.startEdge, 'left') || strcmpi(obj.phaseCorrOpts.startEdge, 'top')
            xLimit = [1 round(1.2*refPeakLocs(peakInd))];
        else
            xLimit = [round(0.9*refPeakLocs(peakInd)) length(refLine)];
        end
        yLimitRef = [0.8*min(refLine(xLimit(1):xLimit(2))) 1.2*max(refLine(xLimit(1):xLimit(2)))];

        xlim(xLimit)
        ylim(yLimitRef)
        title("Reference: x_p = " + num2str(refPeakLocs(peakInd)) )
        set(gca, 'fontsize', 12)

        for i = 1:N
            if i == 1                
                yLimitData = [0.8*min(refLine(xLimit(1):xLimit(2))) 1.2*max(currLineCell{1}(xLimit(1):xLimit(2)))];
            end
            nexttile
            plot(currLineCell{i})
            hold on
            scatter(currPeaksCell{i}(:,1), 1.05*currPeaksCell{i}(:,2), 'v', 'filled')
            if size(currPeaksCell{i}, 1) >= peakInd
                scatter(currPeaksCell{i}(peakInd, 1), 1.05*currPeaksCell{i}(peakInd,2), 'v', 'filled', 'MarkerFaceColor', [0.47 0.9 0.19])
                title("Frame " + num2str(timesteps(i)) + ": x_p = " + num2str(currPeaksCell{i}(peakInd, 1)) )
            else
                title("Frame " + num2str(timesteps(i)) + ": peak " + num2str(peakInd) + " not detected")
            end
            hold off
            xlim(xLimit)
            ylim(yLimitData)
        end
    end

    function animate(obj, timesteps, framerate, opts)
    % Animate the reconstructed surface or phase.
    %   Plots the surface elevation or phase (or an array passed in opts.data)
    %   frame by frame, with optional plane/mean/constant subtraction,
    %   NaN-frame interpolation, smoothing and a time or frame annotation.
    %
    %   Example: animate(1:200, 24, quantity="phase")
    %    Inputs:
    %        timesteps          - timesteps to show ([] = all in memory).
    %                             Refers to positions along the third
    %                             dimension of opts.data when importing data.
    %        framerate          - playback rate (fps)
    %        opts               - name-value display options (data, ZLim,
    %                             view, colormap, camFPS, subtractPlane,
    %                             subtractMean, smoothing, ...).
    %                             The time label counts frameStep camera
    %                             frames per timestep, 1 by default.

        arguments
            obj
            timesteps               (1,:) double {mustBeInteger, mustBePositive} = [];
            framerate               (1,1) double  = 30;
            opts.quantity           (1,1) string ...
                {mustBeMember(opts.quantity, ["elevation", "phase"])} ...
                                                  = "elevation";
            opts.camFPS             (1,1) double  = 1;
            opts.data                     cell    = {};
            opts.showTime           (1,1) logical = true;
            opts.subtractPlane      (1,1) logical = false;
            opts.subtractMean       (1,1) logical = false;
            opts.subtractConst                    = [];
            opts.smoothing          (1,1) logical = false;
            opts.smoothingSigma     (1,1) double  = 2;
            opts.annotStartTime           double {mustBeScalarOrEmpty} = [];
            opts.fillNanFrames      (1,1) logical = false;
            opts.ZLim               (1,2) double  = [0 0];
            opts.lightPosition      (1,3) double  = [1 1 5];
            opts.FontSize           (1,1) double  = 16;
            opts.DataAspectRatio    (1,3) double  = [2 2 1];
            opts.view               (1,2) double  = [23.2 23.8]
            opts.frameStep          (1,1) double  = 1;
            opts.figPosition        (1,4) double  = [0.05 0.13 0.6 0.6];
            opts.timeFormat               string  = "";
            opts.colormap                         = [];
        end

        [dataArray, xMesh, yMesh, meshUnits, timesteps] = ...
                    animationData(obj, timesteps, opts);

        pauseTime = 1/framerate;

        if isequal(opts.ZLim, [0 0])
            zMin = prctile(dataArray(1:4:end,1:4:end,:), 0.01, 'all');
            zMax = prctile(dataArray(1:4:end,1:4:end,:), 99.99, 'all');
        else
            zMin = opts.ZLim(1);
            zMax = opts.ZLim(2);
        end

        midHeight = (zMin + zMax)/2;
        amp = (zMax - zMin)/2;

        figHndl = figure('Units', 'normalized', 'WindowStyle', 'normal', ...
                        'Position', opts.figPosition);
        axHndl = axes();

        surfHndl = surfl(axHndl, xMesh, yMesh, dataArray(:,:,1), 'light', 'EdgeColor', 'none');
        material dull
        if ~isempty(opts.colormap)
            colormap(opts.colormap)
        end

        % surfHndl(1).AmbientStrength = 0.4;
        surfHndl(2).Style = 'infinite';
        surfHndl(2).Position = opts.lightPosition;

        xlim([min(xMesh, [], 'all'), max(xMesh, [], 'all')])
        ylim([min(yMesh, [], 'all'), max(yMesh, [], 'all')])
        zlim(axHndl, [midHeight - 1.5*amp, midHeight + 2*amp])

        cbHndl = colorbar;

        if strcmpi(opts.quantity, "elevation")
            cbHndl.Label.String = 'Elevation (mm)';
        elseif strcmpi(opts.quantity, 'phase')
            cbHndl.Label.String = '\Delta\phi (rad)';
        end
        clim(axHndl, [midHeight - 0.95*amp, midHeight + 0.95*amp])

        xlabel(axHndl, "x " + meshUnits)
        ylabel(axHndl, "y " + meshUnits)
        if strcmpi(opts.quantity, "elevation")
            zlabel(axHndl, 'z (mm)')
        elseif strcmpi(opts.quantity, "phase")
            zlabel(axHndl, '\Delta\phi (rad)')
        end

        set(axHndl, 'fontsize', opts.FontSize)
        set(axHndl, 'view' , opts.view)
        set(figHndl, 'Position', opts.figPosition)
        set(axHndl, 'Position', [0.09,0.10,0.775,0.815])
        cbHndl.Position = [0.917,0.11,0.02,0.815];

        if opts.showTime
            annotHndl = annotation('textbox', [0.09, 0.8, 0.15, 0.0550], 'String', '', 'FontSize', opts.FontSize + 2, 'EdgeColor', 'none');
            if strlength(opts.timeFormat) ~= 0
                timeFormat = opts.timeFormat;
            else
                if opts.camFPS == 1
                    timeFormat = "Frame = %05g";
                else
                    timeFormat = "t = %.3f s";
                end
            end
            if isempty(opts.annotStartTime)
                if opts.camFPS == 1
                    opts.annotStartTime = timesteps(1);
                else
                    opts.annotStartTime = 0;
                end
            end
            timeString = sprintf(timeFormat, opts.annotStartTime);
            set(annotHndl, 'String', timeString)
        end

        set(gca, 'DataAspectRatio', opts.DataAspectRatio);

        pause(pauseTime)

        for i = 2:size(dataArray, 3)
            if ~ishghandle(figHndl)
                break
            end
            surfHndl(1).ZData = dataArray(:,:,i);

            if opts.showTime
                elapsed = (timesteps(i) - timesteps(1))*opts.frameStep/opts.camFPS;
                timeString = sprintf(timeFormat, opts.annotStartTime + elapsed);
                set(annotHndl, 'String', timeString)
            end

            pause(pauseTime)
        end
    end

    function exportVideo(obj, timesteps, framerate, opts)
    % Animate and export a video of the reconstructed surface or phase.
    %   Plots the surface elevation or phase (or an array passed in
    %   opts.data) frame by frame, with optional plane/mean/constant
    %   subtraction, NaN-frame interpolation, smoothing and a time or frame
    %   annotation. Exports to .mp4 format frame by frame if using the
    %   opts.fast option, or exports each frame to a .png image in a
    %   temporary folder for higher quality if opts.fast is off (default)
    %   and animates the images into a video at the end.
    %
    %   Example: exportVideo(1:200, 24, quantity="phase")
    %    Inputs:
    %        timesteps          - timesteps to show ([] = all in memory).
    %                             Refers to positions along the third
    %                             dimension of opts.data when importing data.
    %        framerate          - video framerate (fps)
    %        opts               - name-value display options (data, ZLim,
    %                             view, colormap, camFPS, subtractPlane,
    %                             subtractMean, smoothing, ...).
    %                             The time label counts frameStep camera
    %                             frames per timestep, 1 by default.
        arguments
            obj
            timesteps               (1,:) double {mustBeInteger, mustBePositive} = [];
            framerate               (1,1) double  = 30;
            opts.quantity           (1,1) string ...
                {mustBeMember(opts.quantity, ["elevation", "phase"])} ...
                                                  = "elevation";
            opts.camFPS             (1,1) double  = 1;
            opts.data                     cell    = {};
            opts.saveAddr                 string  = [];
            opts.overwriteFile      (1,1) logical = false;
            opts.fast               (1,1) logical = false;
            opts.showTime           (1,1) logical = true;
            opts.subtractPlane      (1,1) logical = false;
            opts.subtractMean       (1,1) logical = false;
            opts.subtractConst                    = [];
            opts.smoothing          (1,1) logical = false;
            opts.smoothingSigma     (1,1) double  = 2;
            opts.annotStartTime           double {mustBeScalarOrEmpty} = [];
            opts.fillNanFrames      (1,1) logical = false;
            opts.ZLim               (1,2) double  = [0 0];
            opts.lightPosition      (1,3) double  = [1 1 5];
            opts.FontSize           (1,1) double  = 16;
            opts.DataAspectRatio    (1,3) double  = [2 2 1];
            opts.view               (1,2) double  = [23.2 23.8]
            opts.frameStep          (1,1) double  = 1;
            opts.imageResolution    (1,1) double  = 150;
            opts.figPosition        (1,4) double  = [0.05 0.13 0.6 0.6];
            opts.timeFormat               string  = "";
            opts.colormap                         = [];
            opts.cleanup            (1,1) logical = false;
        end    

        if isempty(opts.saveAddr)
            opts.saveAddr = uigetdir();
            if opts.saveAddr == 0
                return
            end
        end

        if ~isfolder(opts.saveAddr)
            mkdir(opts.saveAddr)
        end

        [dataArray, xMesh, yMesh, meshUnits, timesteps] = ...
                    animationData(obj, timesteps, opts);

        videoFilename = fullfile(opts.saveAddr, (obj.caseID + ".mp4"));

        if ~opts.overwriteFile
            videoSuffix = 2;
            while isfile(videoFilename)
                videoFilename = sprintf('%s_%g.mp4', fullfile(opts.saveAddr, obj.caseID), videoSuffix);
                videoSuffix = videoSuffix + 1;
            end
        end

        v = VideoWriter(videoFilename, 'MPEG-4');
        v.FrameRate = framerate;
        v.Quality = 100;
        open(v)

        figHndl = figure('Units', 'normalized', 'WindowStyle', 'normal', ...
                      'Position', opts.figPosition);
        axHndl = axes;

        if ~opts.fast
            mkdir(fullfile(opts.saveAddr, "tempImages_" + obj.caseID));
        end

        if isequal(opts.ZLim, [0 0])
            zMin = prctile(dataArray(1:4:end,1:4:end,:), 0.01, 'all');
            zMax = prctile(dataArray(1:4:end,1:4:end,:), 99.99, 'all');
        else
            zMin = opts.ZLim(1);
            zMax = opts.ZLim(2);
        end

        midHeight = (zMin + zMax)/2;
        amp = (zMax - zMin)/2;

        surfHndl = surfl(axHndl, xMesh, yMesh, dataArray(:,:,1), 'light', ...
                    'EdgeColor', 'none');

        material dull
        if ~isempty(opts.colormap)
            colormap(opts.colormap)
        end

        % surfHndl(1).AmbientStrength = 0.4;
        surfHndl(2).Style = 'infinite';
        surfHndl(2).Position = opts.lightPosition;

        xlim([min(xMesh, [], 'all'), max(xMesh, [], 'all')])
        ylim([min(yMesh, [], 'all'), max(yMesh, [], 'all')])

        zlim(axHndl, [midHeight - 1.5*amp, midHeight + 2*amp])

        cbHndl = colorbar;
        if strcmpi(opts.quantity, "elevation")
            cbHndl.Label.String = 'Elevation (mm)';
        elseif strcmpi(opts.quantity, "phase")
            cbHndl.Label.String = '\Delta\phi (rad)';
        end
        clim(axHndl, [midHeight - 0.95*amp, midHeight + 0.95*amp])

        xlabel(axHndl, "x " + meshUnits)
        ylabel(axHndl, "y " + meshUnits)
        if strcmpi(opts.quantity, "elevation")
            zlabel(axHndl, 'z (mm)')
        elseif strcmpi(opts.quantity, "phase")
            zlabel(axHndl, '\Delta\phi (rad)')
        end

        set(axHndl, 'fontsize', opts.FontSize)
        set(axHndl, 'view' , opts.view)
        set(axHndl, 'Position', [0.09,0.10,0.775,0.815])
        cbHndl.Position = [0.917,0.11,0.02,0.815];

        if opts.showTime
            annotHndl = annotation('textbox', [0.09, 0.8, 0.15, 0.0550], 'String', '', 'FontSize', opts.FontSize + 2, 'EdgeColor', 'none');
            if strlength(opts.timeFormat) ~= 0
                timeFormat = opts.timeFormat;
            else
                if opts.camFPS == 1
                    timeFormat = "Frame = %05g";
                else
                    timeFormat = "t = %.3f s";
                end
            end
            if isempty(opts.annotStartTime)
                if opts.camFPS == 1
                    opts.annotStartTime = timesteps(1);
                else
                    opts.annotStartTime = 0;
                end
            end
            timeString = sprintf(timeFormat, opts.annotStartTime);
            set(annotHndl, 'String', timeString)
        end

        set(gca, 'DataAspectRatio', opts.DataAspectRatio);

        if opts.fast
            frame = getframe(figHndl);
            writeVideo(v, frame)
        else
            exportgraphics(figHndl, ...
                fullfile(opts.saveAddr, "tempImages_" + obj.caseID, ...
                           sprintf("tempImage_%05g.png", 1)), ...
                           'Resolution', opts.imageResolution)
        end

        for i = 2:size(dataArray, 3)
            if ~ishghandle(figHndl)
                break
            end
            surfHndl(1).ZData = dataArray(:,:,i);

            if opts.showTime
                elapsed = (timesteps(i) - timesteps(1))*opts.frameStep/opts.camFPS;
                timeString = sprintf(timeFormat, opts.annotStartTime + elapsed);
                set(annotHndl, 'String', timeString)
            end

            if opts.fast
                frame = getframe(figHndl);
                writeVideo(v, frame)
            else
                exportgraphics(figHndl, ...
                    fullfile(opts.saveAddr, "tempImages_" + obj.caseID, ...
                               sprintf("tempImage_%05g.png", i)), ...
                               'Resolution', opts.imageResolution)
            end
        end

        % gather images and create a video
        if ~opts.fast
            filenames = dir(fullfile(opts.saveAddr, "tempImages_" + obj.caseID, "*.png"));

            for i = 1:length(filenames)
                frame = imread(fullfile(filenames(i).folder, filenames(i).name));
                if size(frame, 2) > 1920
                    frame = imresize(frame, 1920/size(frame,2));
                end
                writeVideo(v, frame)
            end
            close(v)

            if opts.cleanup
                rmdir(fullfile(opts.saveAddr, "tempImages_" + obj.caseID), 's')
            end
        else
            close(v)
        end
    end

    function animateImages(obj, timesteps, framerate)
    % Preprocess then animate the image sequence.
        arguments
            obj
            timesteps (1,:) double {mustBeInteger, mustBePositive} = obj.procOpts.timesteps
            framerate (1,1) double = 5
        end
        FtpSolver.checkTimesteps(timesteps, obj.source.fullRange(2));

        figHndl = figure();
        axHndl = axes(figHndl);

        pauseTime = 1/framerate;

        img = FtpSolver.preprocessFrame(obj, obj.readImage(timesteps(1)));

        [values, edges] = histcounts(img, 'Normalization','cdf');
        maxThresh = 1.1*edges(find(values > 0.999, 1, 'first'));
        minThresh = edges(find(values > 0.001, 1, 'first'));

        imHndl = imshow(img, [minThresh maxThresh], 'Parent', axHndl);
        title(num2str(timesteps(1)))
        pause(pauseTime)

        for timestep = timesteps(2:end)
            if ~ishghandle(figHndl)
                break
            end

            img = FtpSolver.preprocessFrame(obj, obj.readImage(timestep));

            set(imHndl, 'CData', img)
            title(axHndl, num2str(timestep))
            pause(pauseTime)
        end
    end

    function animateRectifiedImages(obj, timesteps, framerate, opts)
    % Rectify (if possible) the image sequence and then animate without additional preprocessing.
        arguments
            obj
            timesteps (1,:) double {mustBeInteger, mustBePositive} = obj.procOpts.timesteps
            framerate (1,1) double = 5
            opts.showDomains (1,1) logical = true
        end
        FtpSolver.checkTimesteps(timesteps, obj.source.fullRange(2));

        figHndl = figure();
        axHndl = axes(figHndl);

        pauseTime = 1/framerate;

        img = obj.readImage(timesteps(1));

        [values, edges] = histcounts(img, 'Normalization','cdf');
        maxThresh = 1.1*edges(find(values > 0.999, 1, 'first'));

        for timestep = timesteps
            if ~ishghandle(figHndl)
                break
            end

            img = obj.readImage(timestep);
            img = FtpSolver.rectifyFrame(obj, img);

            if timestep == timesteps(1)
                imHndl = imshow(img, [0 maxThresh], 'Parent', axHndl);
                if opts.showDomains
                    obj.overlayDomainRectangles(imHndl.Parent)
                end
            else
                set(imHndl, 'CData', img)
            end

            title(axHndl, num2str(timestep))
            pause(pauseTime)
        end
    end

    function testFaultDetection(obj, timesteps)
    % Show the residues, residue boxes and flagged regions of a few frames.
    %   Runs each frame through the processing pipeline up to unwrapAndFlag
    %   and shows one timestep at a time in four panels, all in the
    %   computational domain without the unwrap margin:
    %     1. the preprocessed fringe image
    %     2. the wrapped phase with its residues (red +1, blue -1) and the
    %        residue boxes
    %     3. the unwrapped phase with the flagged regions
    %     4. the faults left in the unwrapped phase, i.e. neighboring pixels
    %        more than pi apart, with the residue boxes
    %   The left and right arrow keys step through the timesteps. The phase
    %   has no 2*pi correction.
    %   Erases all results held in memory from a previous call to solve(),
    %   but keeps the diagnostics of that run.
        arguments
            obj
            timesteps (1,:) double {mustBeInteger, mustBePositive}
        end
        if ~obj.procOpts.unwrapping
            error("Fault detection runs only when the phase is unwrapped. " + ...
                "Call setUnwrapping(true).")
        end
        FtpSolver.checkTimesteps(timesteps, obj.source.fullRange(2));

        % prepareRun() allocates the result stacks for all of
        % procOpts.timesteps and, with streaming on, replaces the result
        % files. With a single timestep and streaming off it allocates one
        % frame and writes nothing. It also resets the diagnostics, which
        % writeCase() still needs for a streamed run.
        solveTimesteps = obj.procOpts.timesteps;
        streaming = obj.outputConfig.streaming;
        diagnosticsOfRun = obj.diagnostics;
        obj.procOpts.timesteps = timesteps(1);
        obj.outputConfig.streaming = false;

        obj.prepareRun();
        obj.allocateStacks([]);     % or writeCase() would save the NaN frame as a result

        obj.procOpts.timesteps = solveTimesteps;
        obj.outputConfig.streaming = streaming;
        obj.diagnostics = diagnosticsOfRun;
        ctx = obj.frameContext();

        % run the frames up to the unwrapping
        nFrames = numel(timesteps);
        frames = cell(1, nFrames);
        for k = 1:nFrames
            [img, ~, discarded] = FtpSolver.preprocessFrame(ctx, obj.readImage(timesteps(k)));
            [rows, cols] = FtpSolver.interiorInds(ctx, size(img));
            heading = sprintf("Timestep %d (%d of %d)", timesteps(k), k, nFrames);

            if discarded
                frames{k} = struct('discarded', true, 'image', img(rows, cols), ...
                    'summary', heading + ": discarded, mean intensity above discardThreshold");
                continue
            end

            [~, ~, frameDetails] = FtpSolver.unwrapAndFlag(ctx, FtpSolver.demodulate(ctx, img));
            frameDetails.discarded = false;
            frameDetails.image = img(rows, cols);

            % neighbors more than pi apart
            jumpDown = abs(diff(frameDetails.phase, 1, 1)) > pi;
            jumpRight = abs(diff(frameDetails.phase, 1, 2)) > pi;
            faults = false(size(frameDetails.phase));
            faults(1:end - 1, :) = jumpDown;
            faults(2:end, :) = faults(2:end, :) | jumpDown;
            faults(:, 1:end - 1) = faults(:, 1:end - 1) | jumpRight;
            faults(:, 2:end) = faults(:, 2:end) | jumpRight;
            frameDetails.faults = faults;

            inBox = false(size(frameDetails.phase));
            for b = frameDetails.boxes.'
                inBox(b(1):b(2), b(3):b(4)) = true;
            end
            nOutside = nnz(faults & ~inBox);

            nResidues = nnz(frameDetails.charge);
            nBoxes = size(frameDetails.boxes, 1);

            switch frameDetails.repair
                case "boxes"
                    status = sprintf("boxes repaired, %d fault pixels outside them", nOutside);
                case "fillFailed"
                    status = "residues left after filling, whole interior unwrapped by unwrap2D";
                otherwise
                    status = "no residues";
            end
            frameDetails.summary = sprintf("%s: %d residues in %d boxes, %s", ...
                heading, nResidues, nBoxes, status);
            frames{k} = frameDetails;
        end

        % four panels which drawFaultFrame fills
        fig = figure('Units', 'normalized', 'Position', [0.05 0.05 0.7 0.7]);
        layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        panelTitles = ["Fringe image"
                       "Wrapped phase, residues (red +1, blue -1) and residue boxes"
                       "Unwrapped phase (rad) and flagged regions"
                       "Neighbors more than pi apart and residue boxes"];
        axesHandles = gobjects(1, 4);
        images = gobjects(1, 4);
        for k = 1:4
            axesHandles(k) = nexttile(layout);
            images(k) = imagesc(axesHandles(k), zeros(size(frames{1}.image)));
            axis(axesHandles(k), 'image');
            title(axesHandles(k), panelTitles(k));
        end
        colormap(axesHandles(1), gray());
        colormap(axesHandles(2), gray());
        clim(axesHandles(2), [-pi pi]);
        colorbar(axesHandles(3));
        colormap(axesHandles(4), [0 0 0; 1 0 0]);
        clim(axesHandles(4), [0 1]);
        linkaxes(axesHandles);

        fig.UserData = struct('frames', {frames}, 'index', 0, ...
            'axesHandles', axesHandles, 'images', images, 'layout', layout, ...
            'overlays', gobjects(0));
        fig.WindowKeyPressFcn = @(src, event) FtpSolver.drawFaultFrame(src, ...
            strcmp(event.Key, 'rightarrow') - strcmp(event.Key, 'leftarrow'));
        FtpSolver.drawFaultFrame(fig, 1);
    end

end

%% ----------- Internal: solve() pipeline -----------
methods (Access = private)
    function prepareRun(obj)
    % Reset loop and prepare everything solve() needs before its loop.
    %  Validates the settings, resets the loop state and diagnostics, and
    %  refreshes the geometry (reloading the images and camera mesh of a
    %  case loaded from a .mat file). Then prepares, peak-tracks and
    %  demodulates the reference image, resamples the polynomial
    %  calibration onto the computational grid, sets up the parallax
    %  geometry, and allocates the result stacks. If streaming is turned
    %  on, the results files are created.

        if obj.outputConfig.elevStorage && strcmpi(obj.elevModel.type, 'none')
            error("Elevation output is on but no elevation model is set. " + ...
                   "Call setElevModelTakeda or setElevModelPoly, or " + ...
                   "setStoredOutputs(elevation=false).")
        end

        if isempty(obj.fringe.periodOrg) || isnan(obj.fringe.periodOrg)
            error("Missing data: fringe.period")
        end

        if strcmpi(obj.demodOpts.method, 'wavelet') ...
                && (isempty(obj.demodOpts.waveletWavelengths) ...
                    || isempty(obj.demodOpts.waveletDivisions))
            error("The wavelet method needs a range of wavelet scales. Call " + ...
                  "setDemodulation(waveletWavelengths=[min max], waveletDivisions=n), " + ...
                  "with the wavelengths in RAW-frame pixels.")
        end

        if ~obj.outputConfig.imageStorage ...
                && ~obj.outputConfig.phaseStorage ...
                && ~obj.outputConfig.elevStorage ...
                && ~isscalar(obj.procOpts.timesteps)
            error("All storage switches are off. Call setStoredOutputs().")
        end

        if obj.outputConfig.streaming
            if strlength(obj.outputConfig.saveFolder) == 0
                error("Streaming writes the results during solve() and " + ...
                    "needs a save folder. Call setSaveFolder(folder) first.")
            end
            if obj.outputConfig.imageStorage
                error("Images cannot be stored when streaming. Call " + ...
                    "setStoredOutputs(images=false) or disableStreaming().")
            end
        end

        obj.diagnostics.flaggedRegions = struct('timestep', {}, 'rects', {});
        obj.diagnostics.phaseCorrectionFailures = struct('timestep', {}, 'candidates', {});
        obj.diagnostics.solveTime = [];
        obj.diagnostics.timesteps = obj.procOpts.timesteps;

        rf = obj.procOpts.resizeFactor;
        rf_o = obj.procOpts.resizeFactorOutput;
        timesteps = obj.procOpts.timesteps;

        % refresh coordinate mesh if running a case loaded from a .mat file
        if ~isfield(obj.worldCoords.mesh, 'xOrg')
            if strlength(obj.cameraCalib.path) > 0 && strcmpi(obj.cameraCalib.type, 'pinhole')
                obj.readCameraCalibration(obj.cameraCalib.path, obj.cameraCalib.camInd);
            end
        end
        % refresh images if running a case loaded from a .mat file
        if strlength(obj.source.refPath) > 0 && isempty(obj.imgData.refRaw)
            obj.reloadInputs();
        end
        obj.updateGeometry();

        obj.preprocessRefImage();
        obj.locateRefPeaks();
        obj.demodulateRef();

        % initialize polynomial calibration model
        [Ny, Nx] = size(obj.imgData.refRaw);
        if obj.outputConfig.elevStorage && strcmpi(obj.elevModel.type, 'polynomial')
            if obj.elevModel.poly.pixelwise
                coeffSrc = obj.elevModel.poly.coeffMatOrg;
            else
                [xMesh, yMesh] = meshgrid(1:Nx, 1:Ny);
                coeffSrc = FtpSolver.evalCoeffSurfaces( ...
                    obj.elevModel.poly.surfaceCoeffs, xMesh, yMesh);
            end
            coeffMat = FtpSolver.shrinkArr(coeffSrc, rf, 'bilinear', Antialiasing=false);


            compRect3 = [obj.procOpts.compRect(1:2), 1, ...
                obj.procOpts.compRect(3:4), ...
                size(obj.elevModel.poly.coeffMatOrg, 3) - 1 ...
                ];
            coeffMat = imcrop3(coeffMat, compRect3);
            coeffMat = FtpSolver.shrinkArr(coeffMat, rf_o, 'bilinear', Antialiasing=false);
            obj.elevModel.poly.coeffMat = single(coeffMat);
        end

        % ray geometry of the 2-D parallax error correction
        obj.worldCoords.mesh.parallax = [];
        if obj.procOpts.parallaxCorrection && obj.outputConfig.elevStorage ...
                && isfield(obj.cameraCalib, 'intrinsics') ...
                && min(size(obj.imgData.ref)) >= 2
            obj.prepareParallaxGeometry();
        end

        % The unwrap margin is NaN after unwrapAndFlag and is left out of
        % the parallax resampling. Without unwrapping it is not masked.
        if obj.procOpts.parallaxCorrection && obj.outputConfig.elevStorage ...
                && isfield(obj.cameraCalib, 'intrinsics') ...
                && ~obj.procOpts.unwrapping
            warning("Parallax error correction is on but unwrapping is disabled. " + ...
                "The unwrap margin is not masked and is included in the resampling.")
        end

        % preallocate stacks
        nInMemory = numel(timesteps);
        if obj.outputConfig.streaming
            nInMemory = min(nInMemory, obj.outputConfig.bufferLength);
        end
        obj.allocateStacks(timesteps(1:nInMemory))

        % when streaming, the result files are created now and filled one
        % buffer at a time during the run
        if obj.outputConfig.streaming
            [rowInds, colInds] = obj.outputInds();
            for quantity = obj.storedQuantities()
                obj.createResultFile(quantity, [numel(rowInds), numel(colInds)], timesteps);
            end
        end
    end

    function allocateStacks(obj, timesteps)
    % Preallocate the result stacks for the given timesteps.
    %   Allocates a NaN-filled single-precision stack for every quantity
    %   whose output switch is on and clears the others.

        [NyImg, NxImg] = size(obj.imgData.ref);
        rf_o = obj.procOpts.resizeFactorOutput;
        stackSize = FtpSolver.shrunkArrSize([NyImg, NxImg], rf_o);
        NyStack = stackSize(1);
        NxStack = stackSize(2);

        obj.phaseData.stack     = [];
        obj.phaseData.timesteps = [];
        obj.elevData.stack      = [];
        obj.elevData.timesteps  = [];
        obj.imgData.stack       = [];
        obj.imgData.timesteps   = [];
        nTimesteps = numel(timesteps);

        if obj.outputConfig.phaseStorage
            obj.phaseData.stack = nan(NyStack, NxStack, nTimesteps, 'single');
            obj.phaseData.timesteps = timesteps;
        end
        if obj.outputConfig.elevStorage
            obj.elevData.stack = nan(NyStack, NxStack, nTimesteps, 'single');
            obj.elevData.timesteps = timesteps;
        end
        if obj.outputConfig.imageStorage
            obj.imgData.stack = nan(NyImg, NxImg, nTimesteps, 'single');
            obj.imgData.timesteps = timesteps;
        end
    end

    function preprocessRefImage(obj)
    % Prepare the reference image.
    %  Crops the scaled reference to the computational domain, removes the
    %  DC component and (optionally) applies a smoothing filter along the
    %  fringe.

        obj.imgData.ref = imcrop(obj.imgData.refScaled, obj.procOpts.compRect);

        if obj.procOpts.dcSubtraction
            obj.imgData.ref = obj.subtractDC(obj.imgData.ref, ...
                obj.fringe.period);
        end

        if obj.procOpts.refImgSmoothing
            if strcmpi(obj.fringe.normalAxis, 'Y')
                obj.imgData.ref = imgaussfilt(obj.imgData.ref, [1e-06 5]);
            else
                obj.imgData.ref = imgaussfilt(obj.imgData.ref, [5 1e-06]);
            end
        end
    end

    function locateRefPeaks(obj)
    % Prepare the spatial phase correction from the reference image.
    %  Selects or validates phaseCorrOpts.trackedPeakInd and measures the
    %  local fringe wavelength and reference peak position on every
    %  correction line.
        nLines = length(obj.phaseCorrOpts.lineInds);
        obj.phaseCorrOpts.refPeakLocs = nan(1, nLines);
        obj.phaseCorrOpts.localPeriod = nan(1, nLines);

        if strcmpi(obj.phaseCorrOpts.method, 'spatial')
            [optInd, isSafeLine, peakLocsCell] = ...
                obj.findOptimalPeakInd(obj.phaseCorrOpts.trackedPeakInd);

            if isempty(obj.phaseCorrOpts.trackedPeakInd)
                if isnan(optInd)
                    error("Spatial phase correction: no peak lies inside the output " + ...
                        "domain with a peak clearance of %.3g fringe periods from the " + ...
                        "'%s' edge on any phase-correction line. Enlarge the output " + ...
                        "domain, or lower peakClearance or adjust peakMinFrac and " + ...
                        "peakProminenceFrac with setPhaseCorrection().", ...
                        obj.phaseCorrOpts.peakClearance, obj.phaseCorrOpts.startEdge)
                end
                obj.phaseCorrOpts.trackedPeakInd = optInd;

            elseif any(~isSafeLine)
                lineStr = strjoin(string(obj.phaseCorrOpts.lineInds(~isSafeLine)), ', ');
                if isnan(optInd)
                    warning("Peak %g is missing or does not lie safely inside the output domain " + ...
                        "on phase-correction line(s) %s, and no peak satisfies the peak clearance " + ...
                        "of %.3g fringe periods from the '%s' edge. Enlarge the output domain, " + ...
                        "or lower peakClearance or adjust peakMinFrac and peakProminenceFrac " + ...
                        "with setPhaseCorrection().", ...
                        obj.phaseCorrOpts.trackedPeakInd, lineStr, obj.phaseCorrOpts.peakClearance, obj.phaseCorrOpts.startEdge)
                else
                    warning("Peak %g is missing or does not lie safely inside the output domain " + ...
                        "on phase-correction line(s) %s. Optimal peak number: %g (closest usable " + ...
                        "peak to the '%s' edge with a peak clearance of %.3g fringe periods). " + ...
                        "Call setPhaseCorrection(trackedPeak=%g), or setPhaseCorrection(trackedPeak=[]) " + ...
                        "to select the peak automatically.", ...
                        obj.phaseCorrOpts.trackedPeakInd, lineStr, optInd, obj.phaseCorrOpts.startEdge, ...
                        obj.phaseCorrOpts.peakClearance, optInd)
                end
            end

            % local wavelength and reference peak position on each line
            peakInd = obj.phaseCorrOpts.trackedPeakInd;
            for i = 1:nLines
                peaksLine = peakLocsCell{i};

                % the wavelength stencil needs a peak on each side of
                % peakInd; leave NaN (skipped by correctPhase) when the
                % required peaks do not exist
                if peakInd < 2 || peakInd > length(peaksLine) - 1
                    continue
                end

                obj.phaseCorrOpts.localPeriod(i) = abs( peaksLine(peakInd + 1) ...
                    - peaksLine(peakInd - 1) ) / 2;
                obj.phaseCorrOpts.refPeakLocs(i) = peaksLine(peakInd);

                if abs(obj.phaseCorrOpts.localPeriod(i) - obj.fringe.periodOrg)/obj.fringe.periodOrg > 0.5
                    warning("Relative difference between local period" + ...
                        " calculated for spatial phase correction and fringe period is greater than 50%.")
                end
            end
        end
    end

    function demodulateRef(obj)
        if strcmpi(obj.demodOpts.method, 'fourier')
            obj.demodulateRefFourier();
            obj.phaseData.waveletFilters = [];
        elseif strcmpi(obj.demodOpts.method, 'wavelet')
            obj.demodulateRefWavelet();
        else
            error("Invalid demodulation method")
        end
    end

    function demodulateRefFourier(obj)
    % Precompute all reference-dependent quantities for FT demodulation.
    %
    % Sets:
    %   obj.phaseData.bandpassFilter   - elliptical super-Gaussian band-pass
    %                                    centered on the carrier, with its
    %                                    axes across and along the fringes
    %   obj.phaseData.refComplexCoeffs - band-passed complex reference signal,
    %                                    hI0 = ifft2(filter .* fft2(I0))
    %   obj.phaseData.fourierPadding   - padding around the image in
    %                                    [pixelsY, pixelsX] format
        
        [nyRef, nxRef] = size(obj.imgData.ref);

        % filter radii as fractions of the carrier frequency
        acrossFrac = obj.demodOpts.filterWidthFrac;
        alongFrac = obj.demodOpts.filterWidthFrac * obj.demodOpts.filterAspectRatio;

        % the filter kernel is long in each direction in inverse proportion
        % to the filter radius in that direction
        alongFringePad = ceil(2/alongFrac * obj.fringe.period);
        acrossFringePad = ceil(1/acrossFrac * obj.fringe.period);

        if strcmpi(obj.fringe.normalAxis, 'Y')
            obj.phaseData.fourierPadding = ...
                [acrossFringePad * (nyRef > 1), alongFringePad * (nxRef > 1)];
        else
            obj.phaseData.fourierPadding = ...
                [alongFringePad * (nyRef > 1), acrossFringePad * (nxRef > 1)];
        end
    
        refPadded = FtpSolver.padImage(obj, obj.imgData.ref);
        [ny, nx] = size(refPadded);

        kxv = 2*pi/nx * [0:floor(nx/2), -ceil(nx/2)+1:-1];
        kyv = 2*pi/ny * [0:floor(ny/2), -ceil(ny/2)+1:-1];
        [kx, ky] = meshgrid(kxv, kyv);

        % carrier from the detected fringe properties
        nVec = obj.fringe.normalVec;
        omega = 2*pi/obj.fringe.period;
        kxG = omega * nVec(1);
        kyG = omega * nVec(2);

        % distance from the carrier, split into components across the
        % fringes (along the fringe normal) and along them
        nUnit = nVec/norm(nVec);
        kAcross = (kx - kxG)*nUnit(1) + (ky - kyG)*nUnit(2);
        kAlong = -(kx - kxG)*nUnit(2) + (ky - kyG)*nUnit(1);

        % elliptical distance: 1 on the filter edge, where the gain is 1/e
        kr = sqrt((kAcross/(omega*acrossFrac)).^2 + (kAlong/(omega*alongFrac)).^2);
        bandpass = exp(-kr.^8);
        bandpass(bandpass < 1e-12) = 0;
        obj.phaseData.bandpassFilter = single(bandpass);

        obj.phaseData.refComplexCoeffs = FtpSolver.cropPadding(obj, ...
            ifft2(obj.phaseData.bandpassFilter .* fft2(refPadded)));
    end

    function demodulateRefWavelet(obj)
    % Wavelet ridge of the reference image.
    %   Builds the Morlet filters for demodOpts.waveletScales and
    %   waveletAngles (morletFilters) and runs the CWT of the reference
    %   image with them. For each pixel it picks the (scale, angle) of
    %   maximum amplitude, smooths that ridge and interpolates the complex
    %   coefficients between the four neighboring (scale, angle) planes.
    %
    %   Sets:
    %     phaseData.waveletFilters   - Fourier-domain filters
    %     phaseData.waveletPadding   - padding of the image on every side
    %                                  before the transform (pixels)
    %     phaseData.refComplexCoeffs - complex reference coefficients on
    %                                  the ridge

        [Ny, Nx] = size(obj.imgData.ref);

        % Filters for the size of the reference image
        [obj.phaseData.waveletFilters, obj.phaseData.waveletPadding] = ...
            FtpSolver.morletFilters(size(obj.imgData.ref), ...
            obj.demodOpts.waveletScales, obj.demodOpts.waveletAngles, ...
            obj.demodOpts.waveletSigma, obj.demodOpts.waveletGamma);

        % Demodulate reference image
        W4D = FtpSolver.morletCWT(obj.imgData.ref, obj.phaseData.waveletFilters, ...
            obj.phaseData.waveletPadding, obj.fringe.normalAxis);
        W4D_abs = abs(W4D);

        % For each pixel, find the (scale, angle) at which the amplitude of
        % the wavelet transform is maximal, then smooth the ridge before
        % extracting the phase
        nScales = size(W4D, 3);
        nAngles = size(W4D, 4);   % 1 for 1-D input regardless of waveletAngles
        sigma_s = 2;              % smoothing of the scale map
        sigma_a = 2;              % smoothing of the angle map

        [~, maxInd] = max(W4D_abs, [], [3 4], 'linear');
        [~, ~, scale_idx_raw, angle_idx_raw] = ind2sub(size(W4D), maxInd);
        s_smooth = imgaussfilt(double(scale_idx_raw), sigma_s);
        a_smooth = imgaussfilt(double(angle_idx_raw), sigma_a);
        s_smooth = max(1, min(nScales - 0.001, s_smooth));
        a_smooth = max(1, min(nAngles - 0.001, a_smooth));

        % interpolate the complex coefficients bilinearly between the four
        % (scale, angle) planes around the smoothed ridge
        [I, J] = ndgrid(1:Ny, 1:Nx);
        s_low = floor(s_smooth); s_high = min(nScales, s_low + 1);
        a_low = floor(a_smooth); a_high = min(nAngles, a_low + 1);
        u = s_smooth - s_low;
        v = a_smooth - a_low;

        idx00 = sub2ind(size(W4D), I, J, s_low,  a_low);
        idx10 = sub2ind(size(W4D), I, J, s_high, a_low);
        idx01 = sub2ind(size(W4D), I, J, s_low,  a_high);
        idx11 = sub2ind(size(W4D), I, J, s_high, a_high);

        W_interp = (1-u).*(1-v).*W4D(idx00) + ...
            u .*(1-v).*W4D(idx10) + ...
            (1-u).* v  .*W4D(idx01) + ...
            u .* v  .*W4D(idx11);

        obj.phaseData.refComplexCoeffs = W_interp;
    end

    function prepareParallaxGeometry(obj)
    % Ray geometry of the 2-D parallax error correction.
    %   The camera ray through STACK node p meets the reference plane at
    %   node p itself, and the plane z = h at the world position
    %   (x + h*a, y + h*b), where (x, y) is the node's position and (a, b)
    %   is the sideways shift of the ray per mm of elevation. The mesh is a
    %   regular grid, so world positions convert to grid positions
    %   (fractional row and column) by an affine map, and in grid units the
    %   sample stored at node p lies at p + h*slope(p), where slope is in
    %   grid pixels per mm of elevation. Its row and column components are
    %   stored in worldCoords.mesh.parallax.
        mesh = obj.worldCoords.mesh;
        [ny, nx] = size(mesh.x);

        K_inv = inv(obj.cameraCalib.intrinsics.K);
        R     = obj.cameraCalib.extrinsics.R;
        t     = obj.cameraCalib.extrinsics.Translation';
        pix = [mesh.xPixel(:), mesh.yPixel(:), ones(nx*ny, 1)]';  % 3 x N homogeneous pixels
        RKuv  = R' * (K_inv * pix);     % ray directions
        rinvT = R' * t;                 % camera-position term
        zSign = -sign(rinvT(3));        % see correctParallax1D

        a  = reshape(zSign * RKuv(1, :) ./ RKuv(3, :), ny, nx);
        b  = reshape(zSign * RKuv(2, :) ./ RKuv(3, :), ny, nx);

        % affine map [x; y] = A*[col - 1; row - 1] + [x(1,1); y(1,1)]
        A = [mesh.x(1, 2) - mesh.x(1, 1), mesh.x(2, 1) - mesh.x(1, 1)
             mesh.y(1, 2) - mesh.y(1, 1), mesh.y(2, 1) - mesh.y(1, 1)];
        Ainv = inv(A);

        obj.worldCoords.mesh.parallax = struct( ...
            'slopeRow', Ainv(2,1)*a + Ainv(2,2)*b, ...
            'slopeCol', Ainv(1,1)*a + Ainv(1,2)*b);
    end

    function processFrames(obj)
    % Process procOpts.timesteps and store the results in frame order.
    %   Frames are read in this function, up to procOpts.readAhead frames
    %   ahead of the workers. processFrame() takes each image to its phase
    %   and, without the temporal phase correction, its elevation. It runs
    %   on the background pool, or in this function when procOpts.nWorkers
    %   is 0. Results arrive in any order and wait in 'results' until all
    %   earlier frames are stored. The temporal phase correction needs the
    %   corrected phase of the frame before, so its 2*pi jump count is found
    %   in this function, frame by frame, and finishFrame() then converts the
    %   phase to elevation on a worker.

        timesteps = obj.procOpts.timesteps;
        nFrames = numel(timesteps);
        streaming = obj.outputConfig.streaming;
        bufferLength = obj.outputConfig.bufferLength;
        storeElev = obj.outputConfig.elevStorage;
        storePhase = obj.outputConfig.phaseStorage;
        temporal = strcmpi(obj.phaseCorrOpts.method, 'temporal');
        numSamples = obj.phaseCorrOpts.numSamples;

        [pool, nWorkers] = obj.getWorkerPool();
        ctx = obj.frameContext();

        if nWorkers == 0
            readAhead = 1;
        elseif isempty(obj.procOpts.readAhead)
            readAhead = nWorkers;
        else
            readAhead = obj.procOpts.readAhead;
        end
        % limit on frames handed out but not yet stored
        maxUnstored = max(1, 2*nWorkers);

        images  = cell(1, nFrames);     % frames read ahead, waiting for a worker
        results = cell(1, nFrames);     % processed frames waiting to be corrected or stored
        isComplete = false(1, nFrames); % the frame is ready to store

        % next frame to read, process, correct and store, as an index into
        % timesteps
        nextRead = 1;
        nextProcess = 1;
        nextCorrect = 1;
        nextStore = 1;

        % jobs running on the workers: a future per job, with the job's
        % kind (1 = processFrame, 2 = finishFrame) and frame index
        futures = [];
        jobs = zeros(0, 2);

        prevSamples = [];   % temporal correction: corrected samples of the previous valid frame
        stackInd = 0;       % position of the last stored frame in the result stacks
        bufferIndex = 1;

        % Each pass corrects, hands out and stores whatever is ready, then
        % collects a finished job. A new frame is read only when nothing
        % else can progress, since readImage blocks this function and the
        % workers would be left waiting.
        while nextStore <= nFrames
            progressed = false;

            % temporal phase correction
            while temporal && nextCorrect <= nFrames && ~isempty(results{nextCorrect})
                result = results{nextCorrect};
                needsElev = storeElev && ~result.discarded;
                if needsElev && nWorkers > 0 && numel(futures) >= nWorkers
                    break   % no free worker for the elevation yet
                end

                nJumps = 0;
                if ~result.discarded
                    [nJumps, result.correctionFailed, result.candidates] = ...
                        FtpSolver.temporalJumpCount(prevSamples, result.phaseSamples, numSamples);
                    prevSamples = result.phaseSamples + 2*pi*nJumps;
                end

                if needsElev && nWorkers == 0
                    result.elev = FtpSolver.finishFrame(ctx, result.phase, nJumps);
                elseif needsElev
                    future = parfeval(pool, @FtpSolver.finishFrame, 1, ...
                        ctx, result.phase, nJumps);
                    if isempty(futures)
                        futures = future;
                    else
                        futures(end + 1) = future; %#ok<AGROW>
                    end
                    jobs(end + 1, :) = [2, nextCorrect]; %#ok<AGROW>
                end
                % ready unless its elevation is still being computed on a worker
                isComplete(nextCorrect) = ~needsElev || nWorkers == 0;

                if storePhase && ~result.discarded
                    result.phase = single(result.phase + 2*pi*nJumps);
                else
                    result.phase = [];
                end
                results{nextCorrect} = result;
                nextCorrect = nextCorrect + 1;
                progressed = true;
            end

            % hand the frames read ahead to free workers
            while nextProcess < nextRead && nextProcess - nextStore < maxUnstored ...
                    && (nWorkers == 0 || numel(futures) < nWorkers)
                if nWorkers == 0
                    results{nextProcess} = FtpSolver.processFrame(ctx, images{nextProcess});
                    isComplete(nextProcess) = ~temporal;
                else
                    future = parfeval(pool, @FtpSolver.processFrame, 1, ...
                        ctx, images{nextProcess});
                    if isempty(futures)
                        futures = future;
                    else
                        futures(end + 1) = future; %#ok<AGROW>
                    end
                    jobs(end + 1, :) = [1, nextProcess]; %#ok<AGROW>
                end
                images{nextProcess} = [];
                nextProcess = nextProcess + 1;
                progressed = true;
            end

            % store the finished frames
            while nextStore <= nFrames && isComplete(nextStore)
                if streaming && stackInd == bufferLength
                    obj.flushBuffer(bufferIndex);
                    stackInd = 0;
                    bufferIndex = bufferIndex + 1;
                end
                stackInd = stackInd + 1;
                obj.storeFrame(stackInd, timesteps(nextStore), results{nextStore});
                obj.reportProgress(nextStore);
                results{nextStore} = [];
                nextStore = nextStore + 1;
                progressed = true;
            end

            if progressed
                continue
            end

            canRead = nextRead <= nFrames && nextRead - nextProcess < readAhead;

            % collect a finished job, without waiting while there is a
            % frame to read
            if ~isempty(futures)
                if canRead
                    [jobInd, output] = fetchNext(futures, 0);
                else
                    [jobInd, output] = fetchNext(futures);
                end
                if ~isempty(jobInd)
                    frameInd = jobs(jobInd, 2);
                    if jobs(jobInd, 1) == 1
                        results{frameInd} = output;
                        isComplete(frameInd) = ~temporal;
                    else
                        results{frameInd}.elev = output;
                        isComplete(frameInd) = true;
                    end
                    futures(jobInd) = [];
                    jobs(jobInd, :) = [];
                    continue    % use the new result before reading another frame
                end
            end

            % read the next frame
            if canRead
                images{nextRead} = obj.readImage(timesteps(nextRead));
                nextRead = nextRead + 1;
                continue
            end

            error("Internal error: frame %d is neither being read nor processed.", ...
                timesteps(nextStore))
        end

        if streaming
            obj.flushBuffer(bufferIndex);
        end
    end

    function storeFrame(obj, stackInd, timestep, result)
    % Store the results of one frame at position stackInd of the stacks.
    %   The stacks are preallocated with NaN, so a discarded frame is left
    %   as it is. Possible unwrapping faults and a failed phase correction
    %   are added to the diagnostics.
        if ~result.discarded
            if obj.outputConfig.phaseStorage
                obj.phaseData.stack(:, :, stackInd) = result.phase;
            end
            if obj.outputConfig.elevStorage
                obj.elevData.stack(:, :, stackInd) = result.elev;
            end
        end

        if obj.outputConfig.imageStorage
            obj.imgData.stack(:, :, stackInd) = result.image;
        end

        if ~isempty(result.flaggedRects)
            obj.diagnostics.flaggedRegions(end + 1) = struct( ...
                'timestep', timestep, 'rects', result.flaggedRects);
        end
        if result.correctionFailed
            obj.diagnostics.phaseCorrectionFailures(end + 1) = struct( ...
                'timestep', timestep, 'candidates', result.candidates);
        end
    end

    function ctx = frameContext(obj)
    % Collect everything the per-frame functions need into a plain struct.
    %   The fields have the names of the solver's properties and hold the
    %   settings and the reference-image data prepared by prepareRun().
    %   The workers get this struct instead of the solver object, so they
    %   cannot change the object, and arrays that no frame needs are left
    %   out.
        ctx.source = obj.source;
        ctx.procOpts = obj.procOpts;
        ctx.fringe = obj.fringe;
        ctx.demodOpts = obj.demodOpts;
        ctx.phaseCorrOpts = obj.phaseCorrOpts;
        ctx.cameraCalib = obj.cameraCalib;
        ctx.outputConfig = obj.outputConfig;

        ctx.worldCoords = obj.worldCoords;
        if isfield(ctx.worldCoords.mesh, 'xOrg')
            ctx.worldCoords.mesh = rmfield(ctx.worldCoords.mesh, {'xOrg', 'yOrg'});
        end

        ctx.elevModel = obj.elevModel;
        if isfield(ctx.elevModel, 'poly')
            ctx.elevModel.poly.coeffMatOrg = [];
        end

        ctx.phaseData = struct( ...
            'bandpassFilter', obj.phaseData.bandpassFilter, ...
            'refComplexCoeffs', obj.phaseData.refComplexCoeffs, ...
            'fourierPadding', obj.phaseData.fourierPadding, ...
            'waveletFilters', obj.phaseData.waveletFilters, ...
            'waveletPadding', obj.phaseData.waveletPadding);
        ctx.refSize = size(obj.imgData.ref);
    end

    function [pool, nWorkers] = getWorkerPool(obj)
    % MATLAB's background pool and the number of its workers to use.
    %   Returns nWorkers = 0 and an empty pool for a run without workers.
    %   nWorkers is capped at the size of the pool, which has one worker
    %   without a Parallel Computing Toolbox licence.
        nWorkers = obj.procOpts.nWorkers;
        pool = [];
        if nWorkers == 0
            return
        end

        pool = backgroundPool();
        if nWorkers > pool.NumWorkers
            warning("The background pool has %d workers. Using %d workers instead of %d.", ...
                pool.NumWorkers, pool.NumWorkers, nWorkers)
            nWorkers = pool.NumWorkers;
        end
    end

    function reportProgress(obj, frameInd)
    % Print the timestep that was just stored, procOpts.timesteps(frameInd).
        if ~obj.outputConfig.reportProgressEnabled
            return
        end
        timesteps = obj.procOpts.timesteps;
        textstring = sprintf('Processing image %5d...', timesteps(frameInd));
        if frameInd > 1
            textstringOld = sprintf('Processing image %5d...', timesteps(frameInd - 1));
            fprintf(repmat('\b', 1, numel(textstringOld)))
            fprintf(textstring)
        else
            % first timestep
            fprintf(textstring)
        end
    end

    function flushBuffer(obj, bufferIndex)
    % Write the buffer held in memory to the result files.
    %   Writes the output subarray of each stored stack into its result
    %   file at the frame offset of buffer number bufferIndex, then
    %   reallocates the stacks for the next buffer unless this was the
    %   last one.

        timesteps = obj.procOpts.timesteps;
        bufferLength = obj.outputConfig.bufferLength;
        firstFrame = (bufferIndex - 1)*bufferLength + 1;     % frame index in the file

        for quantity = obj.storedQuantities()
            obj.writeFrames(quantity, obj.outputSubarray(quantity), firstFrame);
        end

        remaining = timesteps(firstFrame + bufferLength:end);
        if ~isempty(remaining)
            obj.allocateStacks(remaining(1:min(end, bufferLength)))
        end
    end

    function refreshAutoPeak(obj)
    % Fill an empty phaseCorrOpts.trackedPeakInd with the automatic choice, if one exists.
        if isempty(obj.phaseCorrOpts.trackedPeakInd)
            optInd = obj.findOptimalPeakInd();
            if ~isnan(optInd)
                obj.phaseCorrOpts.trackedPeakInd = optInd;
            end
        end
    end

    function [optInd, isSafeLine, peakLocsCell] = findOptimalPeakInd(obj, peakInd)
    % Find which phase-correction peaks can be tracked inside the output domain.
    %
    %   [optInd, isSafeLine, peakLocsCell] = findOptimalPeakInd(obj, peakInd)
    %
    %   Detects the reference peaks on every phase-correction line. A peak
    %   is eligible if it lies inside the output domain and at least
    %   phaseCorrOpts.peakClearance fringe periods from the start edge. The
    %   first and last peaks on a line are never eligible, because the
    %   local period in locateRefPeaks needs a peak on each side.
    %
    %   optInd        - recommended trackedPeakInd: the largest, over the
    %                   lines, of the first eligible peak on each line. NaN
    %                   when no line has an eligible peak, or when the
    %                   reference image, fringe period, fringe normal axis,
    %                   correction lines or domains are not set yet.
    %   isSafeLine    - true on the lines where peakInd is eligible. All
    %                   false when peakInd is omitted or empty.
    %   peakLocsCell  - detected peak positions on each line, RAW frame,
    %                   flipped for startEdge "right" or "bottom"

        if nargin < 2
            peakInd = [];
        end

        nLines = length(obj.phaseCorrOpts.lineInds);
        optInd = nan;
        isSafeLine = false(1, nLines);
        peakLocsCell = cell(1, nLines);

        if isempty(obj.imgData.refRaw) || nLines == 0 ...
                || ~isfield(obj.fringe, 'periodOrg') ...
                || isempty(obj.fringe.periodOrg) ...
                || isnan(obj.fringe.periodOrg) ...
                || strlength(string(obj.fringe.normalAxis)) == 0 ...
                || isempty(obj.procOpts.compRectOrg) ...
                || isempty(obj.procOpts.outputRectOrg)
            return
        end

        % safe window along the pattern normal axis, RAW frame
        compRectOrg = obj.procOpts.compRectOrg;
        outputRectOrg = obj.procOpts.outputRectOrg;
        if strcmpi(obj.fringe.normalAxis, 'X')
            winStart = compRectOrg(1) + outputRectOrg(1) - 1;
            winEnd   = winStart + outputRectOrg(3);
        else
            winStart = compRectOrg(2) + outputRectOrg(2) - 1;
            winEnd   = winStart + outputRectOrg(4);
        end

        safetyDist = obj.phaseCorrOpts.peakClearance * obj.fringe.periodOrg;

        % the starting edge is winEnd for 'right'/'bottom' (where the peak
        % trains are flipped) and winStart otherwise
        if strcmpi(obj.phaseCorrOpts.startEdge, 'right') || strcmpi(obj.phaseCorrOpts.startEdge, 'bottom')
            safeLo = winStart;
            safeHi = winEnd - safetyDist;
        else
            safeLo = winStart + safetyDist;
            safeHi = winEnd;
        end

        % detect and evaluate every line
        optIndsPerLine = nan(1, nLines);
        for i = 1:nLines
            [~, peakLocs] = FtpSolver.detectFringePeaks(obj, obj.imgData.refRaw, obj.phaseCorrOpts.lineInds(i));

            if strcmpi(obj.phaseCorrOpts.startEdge, 'right') || strcmpi(obj.phaseCorrOpts.startEdge, 'bottom')
                peakLocs = flip(peakLocs);
            end

            peakLocsCell{i} = peakLocs;

            % inside the safe window, with a neighbor on each side
            eligible = peakLocs >= safeLo & peakLocs <= safeHi;
            if ~isempty(eligible)
                eligible(1) = false;
                eligible(end) = false;
            end

            firstEligible = find(eligible, 1, 'first');
            if ~isempty(firstEligible)
                optIndsPerLine(i) = firstEligible;
            end

            if ~isempty(peakInd) && peakInd >= 2 && peakInd <= length(peakLocs) - 1
                isSafeLine(i) = eligible(peakInd);
            end
        end

        if ~all(isnan(optIndsPerLine))
            optInd = max(optIndsPerLine);   % NaN lines are ignored by max
        end
    end

end

%% ----------- Internal: per-frame pipeline -----------
methods (Static, Hidden)
    function result = processFrame(ctx, img)
    % Process one frame, from the raw image to its phase and elevation.
    %   Called by processFrames(), on a worker when solving in parallel.
    %   Inputs:
    %     ctx           - frame context (see frameContext)
    %     img           - the frame as read from file
    %   Output: a struct with fields
    %     discarded        - true if the frame exceeded discardThreshold
    %     image            - COMP-frame image, if images are stored
    %     phase            - STACK-frame phase. With the temporal phase
    %                        correction it has no 2*pi correction yet
    %     phaseSamples     - phase at the temporal correction's sample
    %                        points (temporal method only)
    %     elev             - elevation, if stored. Left empty with the
    %                        temporal method, where finishFrame() computes
    %                        it once the 2*pi correction is known
    %     flaggedRects     - bounding boxes of possible unwrapping faults
    %     correctionFailed - true if the spatial phase correction failed
    %     candidates       - jump counts behind a failed phase correction

        result = struct('discarded', false, 'image', [], 'phase', [], ...
            'phaseSamples', [], 'elev', [], 'flaggedRects', [], ...
            'correctionFailed', false, 'candidates', []);

        [img, currPeakLocs, result.discarded] = ...
            FtpSolver.preprocessFrame(ctx, img);

        if ctx.outputConfig.imageStorage
            result.image = single(img);
        end
        if result.discarded
            return
        end

        phase = FtpSolver.demodulate(ctx, img);
        [phase, result.flaggedRects] = FtpSolver.unwrapAndFlag(ctx, phase);

        switch ctx.phaseCorrOpts.method
            case "temporal"
                % the 2*pi correction depends on the previous frame, so
                % processFrames() applies it when it has the frames in order
                result.phaseSamples = FtpSolver.temporalSamples(ctx, phase);
                result.phase = phase;
                return
            case "spatial"
                [nJumps, result.correctionFailed, result.candidates] = ...
                    FtpSolver.spatialJumpCount(ctx, phase, currPeakLocs);
                phase = phase + 2*pi*nJumps;
        end

        if ctx.outputConfig.phaseStorage
            result.phase = single(phase);
        end
        result.elev = single(FtpSolver.calculateElevation(ctx, phase));
    end

    function elev = finishFrame(ctx, phase, nJumps)
    % Elevation of a frame whose 2*pi correction was found after processFrame().
    %   Second stage of the temporal phase correction: adds nJumps
    %   multiples of 2*pi to the phase and converts it to elevation.

        elev = single(FtpSolver.calculateElevation(ctx, phase + 2*pi*nJumps));
    end
end

methods (Static, Access = private)
    function img = rectifyFrame(ctx, img)
    % Interpolate any burnt pixels and map a raw camera image onto the world plane.
    %   Polynomial calibration: dewarp. Pinhole calibration: one bilinear
    %   interpolation through the precomputed map of buildRectificationMap,
    %   which removes the lens distortion and applies the projective
    %   transform together. Without a camera calibration the image is
    %   returned as it is.
        img = single(img);
        if ~isempty(ctx.procOpts.burntPixelMask)
            img = FtpSolver.interpBurntPixels(ctx, img);
        end
        if strcmpi(ctx.cameraCalib.type, 'polynomial')
            img = interp2(ctx.cameraCalib.Gx, ctx.cameraCalib.Gy, img, ctx.cameraCalib.GSx, ctx.cameraCalib.GSy, 'linear');
            img(isnan(img)) = 0;
        elseif strcmpi(ctx.cameraCalib.type, 'pinhole')
            img = interp2(img, ctx.cameraCalib.mapCols, ctx.cameraCalib.mapRows, 'linear', 0);
        end
    end

    function img = interpBurntPixels(ctx, img)
    % Fill the burnt pixels using the weights from prepBurntPixelInterp().
        lin = ctx.procOpts.burntPixelStruct.linIdx;
        bLin = ctx.procOpts.burntPixelStruct.boundaryIdx;
        W = ctx.procOpts.burntPixelStruct.weights;

        img(lin) = W * img(bLin);
    end

    function [img, currPeakLocs, discardFrame] = preprocessFrame(ctx, img)
    % Bring a frame into the computational frame.
    %  Interpolates bad pixels, applies the camera calibration
    %  (rectifyFrame), flags the frame for discarding, locates the
    %  spatial phase-correction peaks in the RAW frame, then resizes,
    %  crops and removes the DC component.
    %  currPeakLocs holds the position of the tracked peak on every
    %  phase-correction line (NaN where it was not found). It is empty
    %  unless the spatial phase correction is selected.

        img = FtpSolver.rectifyFrame(ctx, img);
        compRectOrg = ctx.procOpts.compRectOrg;

        discardFrame = false;
        % check if image should be discarded
        if ~isempty(ctx.procOpts.discardThreshold)
            imgMean = mean(imcrop(img, compRectOrg), 'all', 'omitmissing');
            if imgMean > ctx.procOpts.discardThreshold
                discardFrame = true;
            end
        end

        currPeakLocs = [];
        if strcmpi(ctx.phaseCorrOpts.method, 'spatial') && ~discardFrame
            currPeakLocs = zeros(1, length(ctx.phaseCorrOpts.lineInds));
            for i = 1:length(ctx.phaseCorrOpts.lineInds)
                [~, peakLocs] = FtpSolver.detectFringePeaks(ctx, img, ctx.phaseCorrOpts.lineInds(i));

                if strcmpi(ctx.phaseCorrOpts.startEdge, 'right') || strcmpi(ctx.phaseCorrOpts.startEdge, 'bottom')
                    peakLocs = flip(peakLocs);
                end
                if length(peakLocs) >= ctx.phaseCorrOpts.trackedPeakInd
                    currPeakLocs(i) = peakLocs(ctx.phaseCorrOpts.trackedPeakInd);
                else
                    currPeakLocs(i) = nan;
                end
            end
        end
        if ctx.procOpts.resizeFactor ~= 1
            img = FtpSolver.shrinkArr(img, ctx.procOpts.resizeFactor);
        end

        if ~isempty(ctx.procOpts.compRect)
            img = imcrop(img, ctx.procOpts.compRect);
        end

        % store the image without background subtraction if it is invalid
        if ctx.procOpts.dcSubtraction && ~discardFrame
            img = FtpSolver.subtractDC(img, ctx.fringe.period);
        end
    end

    function [peakVals, peakLocs] = detectFringePeaks(ctx, img, lineInd)
        compRectOrg = ctx.procOpts.compRectOrg;
        if strcmpi(ctx.fringe.normalAxis, 'X')
            cropStart = compRectOrg(1);
            cropEnd = compRectOrg(1) + compRectOrg(3);
            phaseCorrLine = double(img(lineInd, :));
        else
            cropStart = compRectOrg(2);
            cropEnd = compRectOrg(2) + compRectOrg(4);
            phaseCorrLine = double(img(:, lineInd));
        end

        segment = phaseCorrLine(cropStart:cropEnd);
        [minHeight, minProm] = FtpSolver.peakThresholds(segment, ...
            ctx.phaseCorrOpts.peakMinFrac, ctx.phaseCorrOpts.peakPromFrac);

        isPeak = islocalmax(phaseCorrLine, ...
                            'MinProminence', minProm, ...
                            'MinSeparation', 0.6*ctx.fringe.periodOrg, ...
                            'FlatSelection', 'first');
        peakLocs = find(isPeak & phaseCorrLine > minHeight);
        peakVals = phaseCorrLine(peakLocs);
    end

    function imgPadded = padImage(ctx, img)
        % Pad an image before Fourier demodulation.
        %   Applies symmetric padding in the direction along the fringe
        %   pattern and zero padding across it.

        if ctx.procOpts.dcSubtraction
            padValue = 0;
        else
            padValue = mean(img, 'all');
        end

        if strcmpi(ctx.fringe.normalAxis, 'Y')
            imgPadded = padarray(img, [ctx.phaseData.fourierPadding(1), 0], padValue);
            imgPadded = padarray(imgPadded, [0, ctx.phaseData.fourierPadding(2)], 'symmetric');
        else
            imgPadded = padarray(img, [0, ctx.phaseData.fourierPadding(2)], padValue);
            imgPadded = padarray(imgPadded, [ctx.phaseData.fourierPadding(1), 0], 'symmetric');
        end
    end

    function arr = cropPadding(ctx, arr)
        % Remove the padding added by padImage().
        pad = ctx.phaseData.fourierPadding;
        arr = arr(pad(1) + 1:end - pad(1), pad(2) + 1:end - pad(2));
    end

    function phase = demodulate(ctx, img)
    % Wrapped phase of a COMP-frame image relative to the reference.
        if strcmpi(ctx.demodOpts.method, 'fourier')
            phase = FtpSolver.demodulateFourier(ctx, img);
        elseif strcmpi(ctx.demodOpts.method, 'wavelet')
            phase = FtpSolver.demodulateWavelet(ctx, img);
        else
            error("Invalid demodulation method")
        end
    end

    function delPhi = demodulateFourier(ctx, img)
    % Find the phase of an image relative to the reference.
    % The band-pass filter and the complex reference coefficients are
    % precomputed by demodulateRefFourier. Only the given image is
    % processed here.

        % Band-pass and inverse transform
        imgPadded = FtpSolver.padImage(ctx, img);
        hI = FtpSolver.cropPadding(ctx, ...
            ifft2(ctx.phaseData.bandpassFilter .* fft2(imgPadded)));

        % Phase difference relative to the reference
        delPhi = angle(hI .* conj(ctx.phaseData.refComplexCoeffs));
    end

    function delPhi = demodulateWavelet(ctx, img)
    % Wavelet phase of an image relative to the reference.
    %  Same ridge extraction and bilinear (scale, angle) interpolation as
    %  demodulateRefWavelet, applied to img.

        [Ny, Nx] = size(img);

        W4D = FtpSolver.morletCWT(img, ctx.phaseData.waveletFilters, ...
            ctx.phaseData.waveletPadding, ctx.fringe.normalAxis);
        W4D_abs = abs(W4D);

        % For each pixel, find the (scale, angle) at which the amplitude of
        % the wavelet transform is maximal, then smooth the ridge before
        % extracting the phase
        nScales = size(W4D, 3);
        nAngles = size(W4D, 4);   % 1 for 1-D input regardless of waveletAngles
        sigma_s = 2;              % smoothing of the scale map
        sigma_a = 2;              % smoothing of the angle map

        [~, maxInd] = max(W4D_abs, [], [3 4], 'linear');
        [~, ~, scale_idx_raw, angle_idx_raw] = ind2sub(size(W4D), maxInd);
        s_smooth = imgaussfilt(double(scale_idx_raw), sigma_s);
        a_smooth = imgaussfilt(double(angle_idx_raw), sigma_a);
        s_smooth = max(1, min(nScales - 0.001, s_smooth));
        a_smooth = max(1, min(nAngles - 0.001, a_smooth));

        % interpolate the complex coefficients bilinearly between the four
        % (scale, angle) planes around the smoothed ridge
        [I, J] = ndgrid(1:Ny, 1:Nx);
        s_low = floor(s_smooth); s_high = min(nScales, s_low + 1);
        a_low = floor(a_smooth); a_high = min(nAngles, a_low + 1);
        u = s_smooth - s_low;
        v = a_smooth - a_low;

        idx00 = sub2ind(size(W4D), I, J, s_low,  a_low);
        idx10 = sub2ind(size(W4D), I, J, s_high, a_low);
        idx01 = sub2ind(size(W4D), I, J, s_low,  a_high);
        idx11 = sub2ind(size(W4D), I, J, s_high, a_high);

        W_interp = (1-u).*(1-v).*W4D(idx00) + ...
            u .*(1-v).*W4D(idx10) + ...
            (1-u).* v  .*W4D(idx01) + ...
            u .* v  .*W4D(idx11);

        delPhi = angle(W_interp .* conj(ctx.phaseData.refComplexCoeffs));
    end

    function [phase, rects, details] = unwrapAndFlag(ctx, phase)
    % Unwrap a phase map, repair and flag the faults of its residues, resize to STACK.
    %   Works on the part of the COMP-frame phase map inside the unwrap
    %   margin. Finds its residues and the residue boxes that hold them in
    %   balanced groups. The phase is unwrapped along dimension 1 and then
    %   along dimension 2. When there are residues, the boxes are first
    %   filled so that the two 1-D passes meet no residue, and each box is
    %   then unwrapped against its fill. If residues remain after the
    %   filling, unwrap2D unwraps the whole interior instead. The boxes,
    %   padded, are returned in rects as the frame's flagged regions
    %   (flaggedRects). processFrames() records them in
    %   diagnostics.flaggedRegions. With unwrapping off the phase stays
    %   wrapped and nothing is flagged. In every case the phase map is then
    %   resized to the STACK frame with the margin set to NaN.
    %
    %   details, used by testFaultDetection, holds the intermediate results
    %   in the unwrap interior (COMP frame), and is [] with unwrapping off:
    %     wrapped       - wrapped phase
    %     phase         - unwrapped phase
    %     charge        - residue charges
    %     boxes         - residue boxes, [firstRow lastRow firstCol lastCol]
    %     flagRects     - flagged regions, as regionprops bounding boxes
    %     repair        - "none", "boxes" or "fillFailed" (residues left
    %                     after the filling)
        [rows, cols, mRow, mCol] = FtpSolver.interiorInds(ctx, size(phase));
        wrapped = phase(rows, cols);

        rects = [];
        details = [];
        if ~ctx.procOpts.unwrapping
            phase = FtpSolver.resizeToStack(ctx, wrapped, mRow, mCol);
            return
        end

        charge = FtpSolver.findResidues(wrapped);
        boxes = FtpSolver.getResidueBoxes(charge);

        repair = "none";
        if isempty(boxes)
            interior = FtpSolver.unwrapAlong(wrapped, 1);
            interior = FtpSolver.unwrapAlong(interior, 2);
        else
            repair = "boxes";
            interior = FtpSolver.unwrapAroundBoxes(wrapped, boxes);
            if isempty(interior)
                % residues are left after filling the boxes
                repair = "fillFailed";
                interior = unwrap2D(wrapped);
            end
        end

        [rects, flagRects] = FtpSolver.flaggedRects(ctx, boxes, size(wrapped), mRow, mCol);
        details = struct('wrapped', wrapped, 'phase', interior, 'charge', charge, ...
            'boxes', boxes, 'flagRects', flagRects, 'repair', repair);

        phase = FtpSolver.resizeToStack(ctx, interior, mRow, mCol);
    end

    function charge = findResidues(phase)
    % Residues of a wrapped phase map.
    %   phase must be wrapped, with every value between -pi and pi.
    %   charge(i, j) is the number of turns the phase makes around the 2x2
    %   square of pixels whose top-left pixel is (i, j). It is 0 where the
    %   phase is consistent and +1 or -1 at a residue. The walk goes right,
    %   down, left and up in image coordinates, and each step is the
    %   wrapped difference between neighboring pixels.
        step = diff(phase, 1, 2);       % from (i, j) to (i, j + 1)
        turnsRight = int8(step >= pi) - int8(step <= -pi);
        step = diff(phase, 1, 1);       % from (i, j) to (i + 1, j)
        turnsDown = int8(step >= pi) - int8(step <= -pi);
        charge = turnsRight(2:end, :) - turnsRight(1:end - 1, :) ...
            + turnsDown(:, 1:end - 1) - turnsDown(:, 2:end);
    end

    function boxes = getResidueBoxes(charge)
    % Boxes that hold the residues of a phase map in balanced groups.
    %   Links every residue either to a residue of opposite charge or to
    %   the nearest edge of the map, choosing the set of links whose total
    %   length is smallest (a minimum-cost matching, solved by matchpairs).
    %   Each pair of residues spans a box, and a residue linked to an edge
    %   spans a box that reaches that edge. The boxes are padded by nPad
    %   pixels on every side, and boxes less than nPad pixels apart are
    %   merged, so the ring of pixels just outside each box, from which
    %   fillBox fills it, lies outside every other box. A merged box holds
    %   whole pairs only, so its residues cancel unless it touches the
    %   edge. Each row of boxes is [firstRow lastRow firstCol lastCol] in
    %   pixels of the phase map, which has one row and one column more than
    %   charge. Empty (0 x 4) when there are no residues.

        nPad = 2;   % pixels added on every side of a box
        boxes = zeros(0, 4);
        ny = size(charge, 1) + 1;     % size of the phase map
        nx = size(charge, 2) + 1;

        idx = find(charge);
        [row, col] = ind2sub(size(charge), idx);
        isP = charge(idx) > 0;
        rowP = row(isP);
        colP = col(isP);
        rowN = row(~isP);
        colN = col(~isP);
        nP = numel(rowP);
        nN = numel(rowN);
        if nP + nN == 0
            return
        end

        % distance from each residue to its nearest edge, and which edge
        % (1 top, 2 bottom, 3 left, 4 right). The residue at (r, c)
        % covers rows r to r + 1 and columns c to c + 1.
        [edgeDistP, sideP] = min([rowP - 1, ny - rowP - 1, colP - 1, nx - colP - 1], [], 2);
        [edgeDistN, sideN] = min([rowN - 1, ny - rowN - 1, colN - 1, nx - colN - 1], [], 2);

        % Cost of every link. Rows are the +1 residues followed by one
        % stand-in for the edge per -1 residue.
        % columns are the -1 residues followed by one stand-in for the edge
        % per +1 residue.
        %   +1 row p,   -1 column n:          length of the pair p-n
        %   +1 row p,   edge column of p:     distance of p to its edge
        %   edge row of n, -1 column n:       distance of n to its edge
        %   edge row,   edge column:          0 (two unused stand-ins)
        % Every other entry is a forbidden link, priced above the cost of
        % linking every residue to its edge so the matching never uses it.
        forbidden = 1 + sum(edgeDistP) + sum(edgeDistN);
        cost = forbidden*ones(nP + nN, nN + nP);
        cost(1:nP, 1:nN) = hypot(rowP - rowN.', colP - colN.');
        cost(sub2ind(size(cost), (1:nP).', nN + (1:nP).')) = edgeDistP;
        cost(sub2ind(size(cost), nP + (1:nN).', (1:nN).')) = edgeDistN;
        cost(nP + 1:end, nN + 1:end) = 0;
        links = matchpairs(cost, forbidden*(nP + nN));

        for k = 1:size(links, 1)
            i = links(k, 1);
            j = links(k, 2);
            if i <= nP && j <= nN
                box = [min(rowP(i), rowN(j)), max(rowP(i), rowN(j)) + 1, ...
                    min(colP(i), colN(j)), max(colP(i), colN(j)) + 1];
            elseif i <= nP
                box = FtpSolver.edgeBox(rowP(i), colP(i), sideP(i), ny, nx);
            elseif j <= nN
                box = FtpSolver.edgeBox(rowN(j), colN(j), sideN(j), ny, nx);
            else
                continue    % two unused stand-ins for the edge
            end
            boxes(end + 1, :) = box; %#ok<AGROW>
        end

        boxes = [max(1, boxes(:, 1) - nPad), min(ny, boxes(:, 2) + nPad), ...
            max(1, boxes(:, 3) - nPad), min(nx, boxes(:, 4) + nPad)];
        boxes = FtpSolver.mergeBoxes(boxes, nPad, [ny nx]);
    end

    function box = edgeBox(r, c, side, ny, nx)
    % Box from the residue at (r, c) to the edge of the map on the given side.
    %   side is 1 top, 2 bottom, 3 left or 4 right. The map has ny rows and
    %   nx columns, and box is [firstRow lastRow firstCol lastCol].
        box = [r, r + 1, c, c + 1];
        switch side
            case 1
                box(1) = 1;
            case 2
                box(2) = ny;
            case 3
                box(3) = 1;
            case 4
                box(4) = nx;
        end
    end

    function boxes = mergeBoxes(boxes, gap, arraySize)
    % Merge boxes that overlap or lie less than gap pixels apart.
    %   Each box is grown by half the gap and clipped to the array. Grown
    %   boxes that overlap or touch, side by side or corner to corner, are
    %   joined into their common bounding box, with the growth taken off
    %   again except on sides that reached the edge of the array. This
    %   repeats until no two grown boxes touch, since a joined box can
    %   reach boxes that neither of its parts reached. A side that comes
    %   within half the gap of the edge of the array is extended to the
    %   edge. Boxes are rows of [firstRow lastRow firstCol lastCol].
        grow = ceil(gap/2);
        while true
            grown = [max(1, boxes(:, 1) - grow), min(arraySize(1), boxes(:, 2) + grow), ...
                max(1, boxes(:, 3) - grow), min(arraySize(2), boxes(:, 4) + grow)];

            % two grown boxes touch when their row ranges and their column
            % ranges both overlap or are adjacent
            touch = grown(:, 1) <= grown(:, 2).' + 1 & grown(:, 1).' <= grown(:, 2) + 1 ...
                & grown(:, 3) <= grown(:, 4).' + 1 & grown(:, 3).' <= grown(:, 4) + 1;
            group = conncomp(graph(touch, 'omitselfloops'));
            nGroups = max(group);

            merged = [accumarray(group(:), grown(:, 1), [], @min), ...
                accumarray(group(:), grown(:, 2), [], @max), ...
                accumarray(group(:), grown(:, 3), [], @min), ...
                accumarray(group(:), grown(:, 4), [], @max)];

            % take the growth off again, except on sides that reached the edge
            merged(:, 1) = merged(:, 1) + grow*(merged(:, 1) > 1);
            merged(:, 2) = merged(:, 2) - grow*(merged(:, 2) < arraySize(1));
            merged(:, 3) = merged(:, 3) + grow*(merged(:, 3) > 1);
            merged(:, 4) = merged(:, 4) - grow*(merged(:, 4) < arraySize(2));

            done = nGroups == size(boxes, 1);
            boxes = merged;
            if done
                break
            end
        end
    end

    function phase = unwrapAroundBoxes(wrapped, boxes)
    % Unwrap a wrapped phase map whose residues all lie in boxes.
    %   Fills every box with a smooth stand-in, checks that the filled map
    %   has no residues, and unwraps it along dimension 1 and then
    %   dimension 2. Inside each box the unwrapped fill then serves as the
    %   reference: every pixel takes its wrapped phase plus the multiples
    %   of 2*pi that brings it closest to the fill. Next to the edge of the
    %   box the fill matches the pixels around it, so the box joins its
    %   surroundings without a fault. phase is empty when residues remain
    %   after the fills.
        phase = [];
        filled = wrapped;
        for k = 1:size(boxes, 1)
            filled = FtpSolver.fillBox(filled, boxes(k, :));
        end
        % check filled pixels for residues
        [ny, nx] = size(filled);
        for k = 1:size(boxes, 1)
            rows = max(1, boxes(k, 1) - 1):min(ny, boxes(k, 2) + 1);
            cols = max(1, boxes(k, 3) - 1):min(nx, boxes(k, 4) + 1);
            window = filled(rows, cols);
            window = window - 2*pi*round(window/(2*pi));    % findResidues needs wrapped values
            if any(FtpSolver.findResidues(window), 'all')
                return
            end
        end
        phase = FtpSolver.unwrapAlong(filled, 1);
        phase = FtpSolver.unwrapAlong(phase, 2);

        for k = 1:size(boxes, 1)
            rows = boxes(k, 1):boxes(k, 2);
            cols = boxes(k, 3):boxes(k, 4);
            reference = phase(rows, cols);
            original = wrapped(rows, cols);
            phase(rows, cols) = original + 2*pi*round((reference - original)/(2*pi));
        end
    end

    function phase = fillBox(phase, box)
    % Fill a box of a wrapped phase map smoothly from the pixels around it.
    %   box is [firstRow lastRow firstCol lastCol]. The ring of pixels just
    %   outside the box is first unwrapped once around the box. The box is
    %   then filled by transfinite interpolation of the unwrapped ring.
    %   Where the box touches the edge of the map the ring is cut. Each
    %   remaining piece is unwrapped on its own and shifted by integer
    %   multiples of 2*pi to lie closest to the first, and a side without a
    %   ring takes the opposite side across the box.
        [ny, nx] = size(phase);
        winRows = max(1, box(1) - 1):min(ny, box(2) + 1);
        winCols = max(1, box(3) - 1):min(nx, box(4) + 1);
        win = phase(winRows, winCols);        % the box and the ring around it
        [my, mx] = size(win);

        % the box and the lines around it in window coordinates
        rows = box(1) - winRows(1) + 1:box(2) - winRows(1) + 1;
        cols = box(3) - winCols(1) + 1:box(4) - winCols(1) + 1;
        above = rows(1) - 1;
        below = rows(end) + 1;
        left = cols(1) - 1;
        right = cols(end) + 1;

        % the ring in order around the box: the row above from left to
        % right, the column right downwards, the row below from right to
        % left, the column left upwards
        ringRows = [repmat(above, 1, numel(cols) + 2), rows, ...
                    repmat(below, 1, numel(cols) + 2), flip(rows)];
        ringCols = [left:right, repmat(right, 1, numel(rows)), ...
                    right:-1:left, repmat(left, 1, numel(rows))];
        inside = ringRows >= 1 & ringRows <= my & ringCols >= 1 & ringCols <= mx;

        % start the walk at a gap, so each piece of the ring is one run of
        % consecutive entries
        if ~all(inside)
            first = find(~inside, 1);
            ringRows = circshift(ringRows, 1 - first);
            ringCols = circshift(ringCols, 1 - first);
            inside = circshift(inside, 1 - first);
        end

        runStarts = find(inside & ~[false, inside(1:end - 1)]);
        runEnds = find(inside & ~[inside(2:end), false]);
        for k = 1:numel(runStarts)
            run = runStarts(k):runEnds(k);
            idx = sub2ind([my mx], ringRows(run), ringCols(run));
            values = unwrap(win(idx));
            if k == 1
                reference = mean(values);
            else
                values = values + 2*pi*round((reference - mean(values))/(2*pi));
            end
            win(idx) = values;
        end

        hasAbove = above >= 1;
        hasBelow = below <= my;
        hasLeft = left >= 1;
        hasRight = right <= mx;
        u = (1:numel(rows)).' / (numel(rows) + 1);   % 0 on the row above, 1 on the row below
        v = (1:numel(cols)) / (numel(cols) + 1);     % 0 on the column left, 1 on the column right

        % the lines around the box, and the corners at the ends of the rows
        [lineAbove, lineBelow, lineLeft, lineRight, cornersAbove, cornersBelow] = deal([]);
        if hasAbove
            lineAbove = win(above, cols);
            cornersAbove = FtpSolver.blend(win(above, max(left, 1)), ...
                win(above, min(right, mx)), v, hasLeft, hasRight);
        end
        if hasBelow
            lineBelow = win(below, cols);
            cornersBelow = FtpSolver.blend(win(below, max(left, 1)), ...
                win(below, min(right, mx)), v, hasLeft, hasRight);
        end
        if hasLeft
            lineLeft = win(rows, left);
        end
        if hasRight
            lineRight = win(rows, right);
        end

        fill = FtpSolver.blend(lineAbove, lineBelow, u, hasAbove, hasBelow) ...
             + FtpSolver.blend(lineLeft, lineRight, v, hasLeft, hasRight) ...
             - FtpSolver.blend(cornersAbove, cornersBelow, u, hasAbove, hasBelow);
        phase(box(1):box(2), box(3):box(4)) = fill + zeros(numel(rows), numel(cols));
    end

    function out = blend(a, b, t, hasA, hasB)
    % Linear interpolation from a (t = 0) to b (t = 1).
    %   With only one of a and b present it is carried across unchanged,
    %   and with neither the result is 0.
        if hasA && hasB
            out = (1 - t).*a + t.*b;
        elseif hasA
            out = a;
        elseif hasB
            out = b;
        else
            out = 0;
        end
    end

    function [rows, cols, mRow, mCol] = interiorInds(ctx, phaseSize)
    % Rows and columns of the COMP-frame phase map inside the unwrap margin.
    %   phaseSize is the size of the phase array. mRow and mCol are the
    %   margins applied along dimensions 1 and 2. A dimension too short to
    %   hold the margin on both sides (1-D data) gets none.
        ny = phaseSize(1);
        nx = phaseSize(2);
        margin = ctx.procOpts.unwrapMargin;      % [mX mY], COMP
        mRow = margin(2) * (ny > 2*margin(2));
        mCol = margin(1) * (nx > 2*margin(1));
        rows = mRow + 1:ny - mRow;
        cols = mCol + 1:nx - mCol;
    end

    function [rects, interiorRects] = flaggedRects(ctx, boxes, interiorSize, mRow, mCol)
    % Flagged regions of a frame: its residue boxes, padded, in the OUTPUT frame.
    %   Pads each residue box by faultDetection.flagPaddingPeriods, merges
    %   the padded boxes that overlap, and converts the bounding box of
    %   each merged region from the unwrap interior (COMP frame) to pixel
    %   coordinates of the result arrays (OUTPUT frame), clipped to them.
    %   Boxes that do not survive the clipping are dropped. interiorRects
    %   are the same regions in the unwrap interior, before the conversion.
    %   Both outputs are empty for a frame without residues.
        rects = [];
        interiorRects = [];
        if isempty(boxes)
            return
        end

        pad = FtpSolver.periodsToPixels(ctx, ctx.procOpts.faultDetection.flagPaddingPeriods, 0);
        regionMask = false(interiorSize);
        for k = 1:size(boxes, 1)
            regionMask(max(1, boxes(k, 1) - pad):min(interiorSize(1), boxes(k, 2) + pad), ...
                max(1, boxes(k, 3) - pad):min(interiorSize(2), boxes(k, 4) + pad)) = true;
        end
        regions = regionprops(regionMask, 'BoundingBox');
        rects = cat(1, regions.BoundingBox);
        interiorRects = rects;

        % unwrap interior (COMP) to OUTPUT frame
        rf_o = ctx.procOpts.resizeFactorOutput;
        outputRect = round(ctx.procOpts.outputRect);
        rects(:, 1:2) = FtpSolver.rescaleCoord(rects(:, 1:2) + [mCol, mRow], rf_o) ...
            - outputRect(1:2) + 1;
        rects(:, 3:4) = rects(:, 3:4) * rf_o;

        % clip to the result arrays, whose far edge lies half a pixel beyond
        % the last pixel center
        bottomRight = min(rects(:, 1:2) + rects(:, 3:4), outputRect(3:4) + 1.5);
        rects(:, 1:2) = max(0.5, rects(:, 1:2));
        rects(:, 3:4) = bottomRight - rects(:, 1:2);
        rects(any(rects(:, 3:4) <= 0, 2), :) = [];
    end

    function phase = resizeToStack(ctx, interior, mRow, mCol)
    % Resize the unwrap interior to the STACK frame, with the margin NaN.
    %   The margin is first filled with the nearest interior values, so the
    %   resize blends only interior phase into the pixels at the interior
    %   edge. Resized pixels whose centers lie in the margin are then set
    %   to NaN.
        rf_o = ctx.procOpts.resizeFactorOutput;
        phase = padarray(interior, [mRow, mCol], 'replicate');
        [ny, nx] = size(phase);
        phase = FtpSolver.shrinkArr(phase, rf_o, 'bilinear', Antialiasing=false);

        % resized pixel k is centered at (k - 0.5)/rf_o + 0.5 in the input
        [nyS, nxS] = size(phase);
        rowCenters = FtpSolver.rescaleCoord(1:nyS, 1/rf_o);
        colCenters = FtpSolver.rescaleCoord(1:nxS, 1/rf_o);
        phase(rowCenters < mRow + 0.5 | rowCenters > ny - mRow + 0.5, :) = NaN;
        phase(:, colCenters < mCol + 0.5 | colCenters > nx - mCol + 0.5) = NaN;
    end

    function n = periodsToPixels(ctx, nPeriods, minPixels)
    % Whole number of COMP-frame pixels spanning nPeriods fringe periods.
        if nargin < 3
            minPixels = 1;
        end
        n = max(minPixels, round(nPeriods * ctx.fringe.period));
    end

    function samples = temporalSamples(ctx, phase)
    % Phase at the sample points of the temporal phase correction.
    %   Returns the STACK-frame phase at phaseCorrOpts.numSamples points
    %   spread along the diagonal of the unwrap interior. Comparing them
    %   between consecutive frames gives the 2*pi correction (see
    %   temporalJumpCount).
        numSamples = ctx.phaseCorrOpts.numSamples;
        [Ny, Nx] = size(phase);

        margin = ceil(ctx.procOpts.unwrapMargin * ctx.procOpts.resizeFactorOutput);
        % no margin along a dimension too short to have one (1-D data)
        margin(2) = margin(2) * (Ny > 2*margin(2));
        margin(1) = margin(1) * (Nx > 2*margin(1));

        rows = floor(linspace(1 + margin(2), Ny - margin(2), numSamples + 2));
        cols = floor(linspace(1 + margin(1), Nx - margin(1), numSamples + 2));
        idx = sub2ind([Ny, Nx], rows(2:end - 1), cols(2:end - 1));
        samples = phase(idx);
    end

    function [nJumps, failed, candidates] = temporalJumpCount(prevSamples, samples, numSamples)
    % Calculates the 2*pi jumps necessary to correct a frame's phase using the previous frame.
    %   prevSamples and samples are the outputs of temporalSamples() for
    %   the previous frame, after its own correction, and for this frame.
    %   Counts the whole 2*pi jumps between the two at every sample point
    %   and returns the count shared by more than half the points. If
    %   there is none, failed is true, nJumps is zero and candidates holds
    %   the count of every point. The first frame has no predecessor
    %   (prevSamples empty) and sets the reference for the rest of the run.

        nJumps = 0;
        failed = false;
        candidates = [];
        if isempty(prevSamples)
            return
        end
        candidates = round((prevSamples - samples) / (2*pi));
        [nJumps, frequency] = mode(candidates);
        if frequency <= numSamples/2
            failed = true;
            nJumps = 0;
        end
    end

    function [nJumps, failed, candidates] = spatialJumpCount(ctx, phase, currPeakLocs)
    % Calculates the 2*pi jumps necessary to correct a frame's phase using the tracked fringe peak.
    %   On each correction line, the shift of the tracked peak from its
    %   reference position gives the true phase difference at the peak's
    %   current position. Comparing it with the demodulated phase there
    %   gives a whole number of 2*pi jumps for that line. This function
    %   returns the count that more than half the lines agree on. If no
    %   line gives a usable count, or fewer than a majority of the lines
    %   agree on the jump, failed is true and nJumps is zero.
    %   processFrames() then records the frame in
    %   diagnostics.phaseCorrectionFailures. candidates holds one count
    %   per correction line and shows NaN where the line could not be
    %   used.

        nJumps = 0;
        failed = true;
        lineInds = ctx.phaseCorrOpts.lineInds(:);
        candidates = nan(1, numel(lineInds));

        refPeakLocs = ctx.phaseCorrOpts.refPeakLocs;
        localPeriod = ctx.phaseCorrOpts.localPeriod;

        % lines on which the tracked peak was found in both images
        lines = find(~isnan(currPeakLocs) & ~isnan(refPeakLocs) & ~isnan(localPeriod));
        if isempty(lines)
            return
        end

        % position of each peak in the phase map (STACK frame)
        switch upper(ctx.fringe.normalAxis)
            case "X"
                rowCol = FtpSolver.RAW2STACK(ctx, [lineInds(lines), currPeakLocs(lines).']);
            case "Y"
                rowCol = FtpSolver.RAW2STACK(ctx, [currPeakLocs(lines).', lineInds(lines)]);
            otherwise
                error("Pattern normal axis not defined.")
        end

        % keep the peaks that fall inside the phase map
        [Ny, Nx] = size(phase);
        inside = rowCol(:, 1) >= 1 & rowCol(:, 1) <= Ny & ...
                 rowCol(:, 2) >= 1 & rowCol(:, 2) <= Nx;
        lines  = lines(inside);
        rowCol = rowCol(inside, :);

        % jumps per line: true phase from the peak shift minus measured phase
        truePhase = 2*pi * (refPeakLocs(lines) - currPeakLocs(lines)) ./ localPeriod(lines);
        measuredPhase = phase(sub2ind([Ny, Nx], rowCol(:, 1), rowCol(:, 2)));
        candidates(lines) = round((truePhase(:) - measuredPhase(:)) / (2*pi));

        counts = candidates(~isnan(candidates));
        if isempty(counts)
            return
        end
        [nJumps, frequency] = mode(counts);
        if frequency <= numel(lineInds)/2
            nJumps = 0;
            return
        end
        failed = false;
    end

    function output = RAW2STACK(ctx, input)
    % Convert (row, col) values from RAW to STACK frame.
        rf = ctx.procOpts.resizeFactor;
        rf_o = ctx.procOpts.resizeFactorOutput;
        compRect = ctx.procOpts.compRect;

        rows = input(:,1);
        cols = input(:,2);

        % RAW to SCALED
        rowsScaled = FtpSolver.rescaleCoord(rows, rf);
        colsScaled = FtpSolver.rescaleCoord(cols, rf);

        % SCALED to COMP
        rowsCrop = rowsScaled - compRect(2) + 1;
        colsCrop = colsScaled - compRect(1) + 1;

        % COMP to STACK
        rowsStack = FtpSolver.rescaleCoord(rowsCrop, rf_o);
        colsStack = FtpSolver.rescaleCoord(colsCrop, rf_o);

        output = round([rowsStack, colsStack]);
    end

    function elev = calculateElevation(ctx, phase)
    % Calculates the surface elevation based on the selected model.
    %   Returns [] when elevation is not stored.
        elev = [];
        if ~ctx.outputConfig.elevStorage || strcmpi(ctx.elevModel.type, 'none')
            return
        end

        if strcmpi(ctx.elevModel.type, 'takeda')
            period = ctx.fringe.period;
            pixelPitch = ctx.worldCoords.scaling.mmPerPixel;

            elev = FtpSolver.evalTakedaElev(phase, ctx.elevModel.L, ...
                                           ctx.elevModel.d, (period*pixelPitch)^-1);
        elseif strcmpi(ctx.elevModel.type, 'polynomial')
            elev = FtpSolver.evalPolyElev(phase, ctx.elevModel.poly.coeffMat);
        end

        if ctx.procOpts.parallaxCorrection
            elev = FtpSolver.correctParallax(ctx, elev);
        end
    end

    function elev = correctParallax(ctx, elev)
    % Resample an elevation map onto the nominal world grid.
    %   A pinhole camera sees each surface point along a slanted ray, so
    %   the pixel nominally associated with world position (x, y) actually
    %   samples the surface at a laterally shifted position whenever the
    %   surface is displaced from the reference plane z = 0. This method
    %   interpolates the elevation at the nominal mesh nodes from the true
    %   sample positions using fixed point iteration. Requires a pinhole
    %   calibration.

        if ~isfield(ctx.cameraCalib, 'intrinsics')
            return
        end

        if min(ctx.refSize) < 2
            elev = FtpSolver.correctParallax1D(ctx, elev);
            return
        end

        tol        = 1e-3;  % convergence tolerance, grid pixels
        maxIter    = 30;
        activeFrac = 0.02;  % share of moving nodes below which only those are iterated
        edgeTol    = 0.05;  % grid pixels, applied to pixels on the edges

        geom = ctx.worldCoords.mesh.parallax;
        [ny, nx] = size(elev);
        valid = isfinite(elev);
        if ~any(valid, 'all')
            return
        end

        % NaN nodes take the nearest valid elevation, only for dRow and dCol
        elevFilled = elev;
        if ~all(valid, 'all')
            [~, nearest] = bwdist(valid);
            elevFilled = elev(nearest);
        end
        % row and column distance (in grid steps) from each node to the
        % point where its elevation was measured
        dRow = elevFilled .* geom.slopeRow;
        dCol = elevFilled .* geom.slopeCol;
        dInterp = griddedInterpolant({1:ny, 1:nx}, cat(3, dRow, dCol), 'linear', 'none');

        % the first guess is the node itself, so the first update uses dRow
        % and dCol directly without interpolation
        [qCol, qRow] = meshgrid(1:nx, 1:ny);
        pRow = qRow - dRow;
        pCol = qCol - dCol;

        % all nodes together while many are still moving
        active = [];
        k = 0;
        while k < maxIter
            k = k + 1;
            % dRow and dCol interpolated at the current guesses
            D = dInterp(pRow, pCol);
            newRow = qRow - D(:, :, 1);
            newCol = qCol - D(:, :, 2);
            moving = abs(newRow - pRow) >= tol | abs(newCol - pCol) >= tol;
            pRow = newRow;
            pCol = newCol;
            if nnz(moving) <= activeFrac * ny * nx
                active = find(moving);
                break
            end
        end

        % then the few that are still moving
        while ~isempty(active) && k < maxIter
            k = k + 1;
            D = dInterp(pRow(active), pCol(active));
            newRow = qRow(active) - D(:, 1);
            newCol = qCol(active) - D(:, 2);
            moving = abs(newRow - pRow(active)) >= tol | abs(newCol - pCol(active)) >= tol;
            pRow(active) = newRow;
            pCol(active) = newCol;
            active = active(moving);
        end

        elevInterp = griddedInterpolant({1:ny, 1:nx}, elev, 'linear', 'none');
        elevOut = elevInterp(pRow, pCol);

        % samples on the edge of the data
        retry = find(isnan(elevOut) & isfinite(pRow) & isfinite(pCol));
        r = pRow(retry);
        c = pCol(retry);
        r = r + (round(r) - r) .* (abs(round(r) - r) < edgeTol);
        c = c + (round(c) - c) .* (abs(round(c) - c) < edgeTol);
        elevOut(retry) = elevInterp(r, c);

        elev = elevOut;
    end

    function elev = correctParallax1D(ctx, elev)
    % Parallax error correction of 1-D data (see correctParallax).
    %   Computes the true position of every sample from its camera ray and
    %   interpolates the elevations back onto the nominal mesh.

        u    = ctx.worldCoords.mesh.xPixel;
        v    = ctx.worldCoords.mesh.yPixel;

        % Back-project every pixel to a world-frame camera ray
        K_inv = inv(ctx.cameraCalib.intrinsics.K);
        R     = ctx.cameraCalib.extrinsics.R;
        t     = ctx.cameraCalib.extrinsics.Translation';

        pix   = [u(:), v(:), ones(numel(u), 1)]';   % 3 x N homogeneous pixels
        RKuv  = R' * (K_inv * pix);                 % 3 x N ray directions
        rinvT = R' * t;                             % camera-position term

        % The elevation is positive when the surface is raised above the
        % reference plane. If the world z-axis points away from the camera,
        % a raised surface has negative world z. Multiplying by
        % -sign(rinvT(3)), which is +1 when z points towards the camera,
        % gives the correct sign either way.
        zSign = -sign(rinvT(3));

        kField = (zSign * elev(:)' + rinvT(3)) ./ RKuv(3, :);
        res    = RKuv .* kField - rinvT;    % 3 x N true world positions

        X_corr = res(1, :);
        Y_corr = res(2, :);

        % handle NaN values
        ok = isfinite(X_corr) & isfinite(Y_corr) & isfinite(elev(:)');

        elev = elev(:);
        if strcmpi(ctx.fringe.normalAxis, 'X')
            elev = interp1(X_corr(ok), elev(ok), ...
                           ctx.worldCoords.mesh.x, 'linear');
        else
            elev = interp1(Y_corr(ok), elev(ok), ...
                           ctx.worldCoords.mesh.y, 'linear');
        end
    end
end

%% ----------- Internal: input, geometry, output and plotting -----------
methods (Access = private)
    function readRefImage(obj, refPath)
    % Read the reference image into imgData.refRaw.
    %   Averages over all frames if given a Davis .set file or a Phantom
    %   .cine file.
        refPath = FtpSolver.absolutePath(refPath);
        obj.source.refPath = refPath;
        [~, ~, ext] = fileparts(refPath);
        ext = lower(ext);
        
        switch ext
            case ".set"
                img = obj.readDavisFrame(refPath, obj.source.refCamInd, 'avg');
            case ".cine"
                [~, info] = readCine(refPath);
                Nt = info.imageCount;
                img = sum(readCine(refPath, 1:Nt), 3, 'double') / Nt;
            case ".im7"
                img = obj.readDavisFrame(refPath, obj.source.refCamInd);
            case {".tiff", ".tif"}
                img = FtpSolver.readTiffFrame(refPath);
            otherwise
                if ~ismember(extractAfter(ext, "."), [imformats().ext])
                    error("Invalid file type for dataset.")
                end
                img = imread(refPath);
        end
        obj.imgData.refRaw = img;
    end

    function initDataset(obj, dataPath)
    % Record where the frames of the dataset are.
    %   dataPath - a Davis .set file, a Phantom .cine file, or any one
    %              file of an image sequence. For an image sequence, every
    %              other file with the same extension in that folder is
    %              treated as a frame, in file-name order.
        dataPath = FtpSolver.absolutePath(dataPath);
        [folder, ~, ext] = fileparts(dataPath);
        ext = lower(ext);
        obj.source.dataPath = dataPath;

        switch ext
            case ".set"
                obj.source.dataFormat = "set";
                obj.source.frameFiles = strings(0, 1);
                nFrames = lvsetsize(char(dataPath));
            case ".cine"
                obj.source.dataFormat = "cine";
                obj.source.frameFiles = strings(0, 1);
                [~, info] = readCine(dataPath);
                nFrames = info.imageCount;
            case ".im7"
                obj.source.dataFormat = "im7";
                obj.source.frameFiles = obj.listFrameFiles(folder, ext);
                nFrames = numel(obj.source.frameFiles);
            case {".tiff", ".tif"}
                obj.source.dataFormat = "tiff";
                obj.source.frameFiles = obj.listFrameFiles(folder, ext);
                nFrames = numel(obj.source.frameFiles);
            otherwise
                if ~ismember(extractAfter(ext, "."), [imformats().ext])
                    error("Invalid file type for dataset.")
                end
                obj.source.dataFormat = "image";
                obj.source.frameFiles = obj.listFrameFiles(folder, ext);
                nFrames = numel(obj.source.frameFiles);
        end

        obj.source.fullRange = [1, nFrames];
        if isempty(obj.procOpts.timesteps)
            obj.procOpts.timesteps = 1:nFrames;
        end
    end

    function files = listFrameFiles(obj, folder, ext)
    % Full paths of the frame files in folder, in file-name order.
        % keep the extension's original case so the pattern matches on
        % case-sensitive file systems
        listing = dir(fullfile(folder, "*" + ext));
        listing = listing(~[listing.isdir]);
        files = fullfile(string({listing.folder}), string({listing.name}))';

        % warn if the reference image is in the data sequence
        isRef = strcmpi(files, obj.source.refPath);
        if any(isRef)
            warning("The reference image is included as frame %d in " + ...
                     "the image sequence.", find(isRef))
        end

        if isempty(files)
            error("No %s files found in %s.", ext, folder)
        end

        % names of different lengths usually mean unpadded frame numbers,
        % which text order puts out of sequence (1, 10, 2, ...)
        names = string({listing(~isRef).name});
        if numel(unique(strlength(names))) > 1
            warning("Frame file names differ in length, so file-name order " + ...
                "may not be frame order. Zero-pad the frame numbers.")
        end
    end

    function img = readImage(obj, timestep)
    % Read frame timestep of the dataset.
        switch obj.source.dataFormat
            case "set"
                img = obj.readDavisFrame(obj.source.dataPath, obj.source.dataCamInd, timestep);
            case "im7"
                img = obj.readDavisFrame(obj.source.frameFiles(timestep), obj.source.dataCamInd);
            case "cine"
                img = readCine(obj.source.dataPath, timestep);
            case "tiff"
                img = FtpSolver.readTiffFrame(obj.source.frameFiles(timestep));
            case "image"
                img = imread(obj.source.frameFiles(timestep));
            otherwise
                error("No dataset loaded.")
        end
    end

    function reloadInputs(obj)
    % Restore the images of a case loaded from a .mat.
    %  Image data and polynomial coefficients are not saved with the object,
    %  so this re-reads the reference image and the dataset listing from
    %  the stored paths, rebuilds the geometry, and reloads the polynomial
    %  calibration if the case used one.

        obj.readRefImage(obj.source.refPath);
        obj.initDataset(obj.source.dataPath);

        if ~isempty(obj.procOpts.burntPixelMask)
            obj.checkBurntPixelMask(obj.procOpts.burntPixelMask);
        end

        obj.rectifyRefImage();
        if strcmpi(obj.elevModel.type, 'polynomial') && isfield(obj.elevModel, 'path')
            obj.setElevModelPoly(obj.elevModel.path)
        end
    end

    function readCameraCalibration(obj, calibPath, camInd)
        % Read camera calibration from .mat or .xml file.
        [~, ~, ext] = fileparts(calibPath);

        if strcmpi(ext, '.mat')
            calib = load(calibPath);
            FtpSolver.checkPinholeVariables(calib, calibPath);
            obj.cameraCalib = calib;
            obj.cameraCalib.type = "pinhole";

            imSize = obj.cameraCalib.intrinsics.ImageSize;
            [~, pTransform, scaling, xMesh, yMesh] = rectifyImagePinhole(zeros(imSize), obj.cameraCalib, 0, obj.procOpts.imgRotAngle);
            obj.cameraCalib.pTransform = pTransform;
            obj.cameraCalib.scaling = scaling;

            obj.worldCoords.mesh.xOrg = xMesh;
            obj.worldCoords.mesh.yOrg = yMesh;

            obj.storePinholeScaling(scaling);

        elseif strcmpi(ext, '.xml')
            calibCell = readDavisCalibration(calibPath);
            calibData = calibCell{camInd,1};
            calibType = calibCell{camInd,2};

            if strcmpi(calibType, "pinhole")
                obj.cameraCalib = calibData;

                imSize = obj.cameraCalib.intrinsics.ImageSize;
                [~, pTransform, scaling, xMesh, yMesh] = rectifyImagePinhole(zeros(imSize), obj.cameraCalib, 0, obj.procOpts.imgRotAngle);
                obj.cameraCalib.pTransform = pTransform;
                obj.cameraCalib.scaling = scaling;

                obj.worldCoords.mesh.xOrg = xMesh;
                obj.worldCoords.mesh.yOrg = yMesh;

                obj.storePinholeScaling(scaling);

            elseif strcmpi(calibType, "polynomial")
                polyCalib = calibData{1};
                orgSize = polyCalib.orgSize;
                [Gx, Gy] = meshgrid(0:orgSize(1) - 1,0:orgSize(2) - 1);

                obj.cameraCalib.A = polyCalib.A;
                obj.cameraCalib.B = polyCalib.B;
                obj.cameraCalib.origin = polyCalib.origin;
                obj.cameraCalib.orgSize = orgSize;
                obj.cameraCalib.dwSize = polyCalib.dwSize;
                obj.cameraCalib.offset = polyCalib.offset;
                obj.cameraCalib.pixelsPerMM = polyCalib.pixelsPerMM;
                obj.cameraCalib.Gx = Gx;
                obj.cameraCalib.Gy = Gy;

                obj.cameraCalib.GSx = polyCalib.GSx;
                obj.cameraCalib.GSy = polyCalib.GSy;

                mmPerPixelX = polyCalib.scaling.X.Slope;
                mmPerPixelY = polyCalib.scaling.Y.Slope;
                offSetX = polyCalib.scaling.X.Offset;
                offSetY = polyCalib.scaling.Y.Offset;

                obj.worldCoords.scaling.mmPerPixelOrg = abs(mmPerPixelX);
                obj.worldCoords.scaling.X.Slope = mmPerPixelX;
                obj.worldCoords.scaling.X.SlopeOrg = mmPerPixelX;
                obj.worldCoords.scaling.X.Unit = 'mm';
                obj.worldCoords.scaling.Y.Slope = mmPerPixelY;
                obj.worldCoords.scaling.Y.SlopeOrg = mmPerPixelY;
                obj.worldCoords.scaling.Y.Unit = 'mm';
                obj.worldCoords.scaling.X.Offset = offSetX;
                obj.worldCoords.scaling.Y.Offset = offSetY;
            else
                error("Calibration %d in %s is neither a pinhole nor a " + ...
                    "polynomial calibration.", camInd, calibPath)
            end
            obj.cameraCalib.type = calibType;
        else
            error("Cannot read the camera calibration %s. It must be a " + ...
                    "DaVis .xml file or a .mat file with the variables " + ...
                    "intrinsics and extrinsics.", calibPath)
        end

        obj.cameraCalib.path = FtpSolver.absolutePath(calibPath);
        obj.cameraCalib.camInd = camInd;
        obj.buildRectificationMap();
    end

    function storePinholeScaling(obj, scalingStruct)
        if obj.procOpts.imgRotAngle == 0
            obj.worldCoords.scaling.X.Offset = scalingStruct.X.Offset;
            obj.worldCoords.scaling.X.Slope = scalingStruct.X.Slope;
            obj.worldCoords.scaling.X.SlopeOrg = scalingStruct.X.Slope;
            obj.worldCoords.scaling.Y.Offset = scalingStruct.Y.Offset;
            obj.worldCoords.scaling.Y.Slope = scalingStruct.Y.Slope;
            obj.worldCoords.scaling.Y.SlopeOrg = scalingStruct.Y.Slope;
        else
            obj.worldCoords.scaling.X.Offset = NaN;
            obj.worldCoords.scaling.X.Slope = NaN;
            obj.worldCoords.scaling.X.SlopeOrg = NaN;
            obj.worldCoords.scaling.Y.Offset = NaN;
            obj.worldCoords.scaling.Y.Slope = NaN;
            obj.worldCoords.scaling.Y.SlopeOrg = NaN;
        end
        obj.worldCoords.scaling.mmPerPixelOrg = scalingStruct.mmPerPixel;
    end

    function rectifyRefImage(obj)
        obj.imgData.refRaw = FtpSolver.rectifyFrame(obj, obj.imgData.refRaw);
        obj.updateGeometry();
    end

    function buildRectificationMap(obj)
    % Precompute where every rectified pixel samples the raw camera image.
    %   For a pinhole calibration, finds for every pixel of the rectified
    %   image the point of the raw camera image it comes from: the pixel
    %   centre is taken back through the projective transform pTransform
    %   to the undistorted camera image, and the lens distortion of the
    %   intrinsics is then applied to it. The column and row of that point
    %   are stored in cameraCalib.mapCols and mapRows.
        if ~strcmpi(obj.cameraCalib.type, 'pinhole')
            return
        end

        RB = obj.cameraCalib.scaling.imageRB;
        [col, row] = meshgrid(1:RB.ImageSize(2), 1:RB.ImageSize(1));
        [xWorld, yWorld] = intrinsicToWorld(RB, col, row);
        [xUndist, yUndist] = transformPointsInverse(obj.cameraCalib.pTransform, xWorld, yWorld);
        [obj.cameraCalib.mapCols, obj.cameraCalib.mapRows] = ...
            FtpSolver.distortPixels(obj.cameraCalib.intrinsics, xUndist, yUndist);
    end

    function sz = calibImageSize(obj)
    % Size [rows cols] of the raw camera image according to the calibration.
    %   Empty when there is no camera calibration.
        switch lower(obj.cameraCalib.type)
            case "pinhole"
                sz = obj.cameraCalib.intrinsics.ImageSize;
            case "polynomial"
                sz = flip(obj.cameraCalib.orgSize);     % stored as [width height]
            otherwise
                sz = [];
        end
    end

    function checkCalibImageSize(obj)
    % Throw an error if the calibration was made for another image size.
    %   Call it while imgData.refRaw still holds the unrectified image.
        szCalib = obj.calibImageSize();
        szImage = size(obj.imgData.refRaw, [1 2]);
        if ~isequal(szCalib, szImage)
            error("The camera calibration is for images of %dx%d pixels " + ...
                "(rows x columns) but the reference image is %dx%d.", ...
                szCalib(1), szCalib(2), szImage(1), szImage(2))
        end
    end

    function checkBurntPixelMask(obj, mask)
    % Throw an error if the size of the burnt pixel mask does not match the image.
        sz = obj.calibImageSize();
        if isempty(sz) && ~isempty(obj.imgData.refRaw)
            sz = size(obj.imgData.refRaw);
        end

        if ~isempty(mask) && ~isempty(sz) && ~isequal(size(mask), sz)
            error("burntPixelMask is %dx%d but the camera image is %dx%d.", ...
                size(mask, 1), size(mask, 2), sz(1), sz(2))
        end
    end

    function prepBurntPixelInterp(obj)
    % Precompute the weights that interpolate burnt pixels from their boundary.
        mask = obj.procOpts.burntPixelMask;
        wRow = obj.procOpts.burntPixelWeights(1);
        wCol = obj.procOpts.burntPixelWeights(2);

        [ny, nx] = size(mask);
        [r, c] = find(mask);
        n = numel(r);
        lin = sub2ind([ny nx], r, c);   % linear indices of burnt pixels
        unk = zeros(ny, nx);   unk(lin) = 1:n;     % burnt-pixel numbering
        dirs = [-1 0 wRow; 1 0 wRow; 0 -1 wCol; 0 1 wCol];
        dg = zeros(n, 1);
        Ai = []; Aj = []; Av = []; Bi = []; Bq = []; Bv = [];
        for k = 1:4
            rq = r + dirs(k,1);
            cq = c + dirs(k,2);
            w = dirs(k,3);
            ok = find(rq >= 1 & rq <= ny & cq >= 1 & cq <= nx);
            dg(ok) = dg(ok) + w;
            q = sub2ind([ny nx], rq(ok), cq(ok));
            j = unk(q);   isU = j > 0;
            Ai = [Ai; ok(isU)];   Aj = [Aj; j(isU)];   Av = [Av; -w*ones(nnz(isU),1)];
            Bi = [Bi; ok(~isU)];  Bq = [Bq; q(~isU)];  Bv = [Bv; w*ones(nnz(~isU),1)];
        end
        A = sparse(1:n, 1:n, dg, n, n) + sparse(Ai, Aj, Av, n, n);
        [bLin, ~, bCol] = unique(Bq);
        B = sparse(Bi, bCol, Bv, n, numel(bLin));
        obj.procOpts.burntPixelStruct.linIdx = lin;
        obj.procOpts.burntPixelStruct.boundaryIdx = bLin;
        obj.procOpts.burntPixelStruct.weights = A \ B;
    end

    function updateGeometry(obj)
    % Recompute all resizeFactor-derived quantities
        rf = obj.procOpts.resizeFactor;
        rf_o = obj.procOpts.resizeFactorOutput;

        obj.fringe.period = obj.fringe.periodOrg * rf;

        % Morlet wavelet scales (Omega0 = 6) in the COMP frame, from the
        % wavelength range given in the RAW frame
        if ~isempty(obj.demodOpts.waveletWavelengths) ...
                && ~isempty(obj.demodOpts.waveletDivisions)
            scaleRange = obj.demodOpts.waveletWavelengths * 6/(2*pi) * rf;
            obj.demodOpts.waveletScales = linspace(scaleRange(1), scaleRange(2), ...
                                                obj.demodOpts.waveletDivisions);
        end

        if ~isempty(obj.worldCoords.scaling)
            obj.worldCoords.scaling.X.Slope = obj.worldCoords.scaling.X.SlopeOrg / rf;
            obj.worldCoords.scaling.Y.Slope = obj.worldCoords.scaling.Y.SlopeOrg / rf;
            obj.worldCoords.scaling.mmPerPixel = obj.worldCoords.scaling.mmPerPixelOrg / rf;
        end

        % an empty margin is filled using the fringe period
        % one period across the fringes and 0.2 periods along them
        p = obj.fringe.periodOrg;
        if isempty(obj.procOpts.unwrapMarginOrg) && ~isempty(p) && ~isnan(p)
            mrg = ceil([1, 0.2] * p);       % [across fringe, along fringe]
            if strcmpi(obj.fringe.normalAxis, 'Y')
                mrg = flip(mrg);
            end
            obj.procOpts.unwrapMarginOrg = mrg;         % [mX mY], RAW
        end
        obj.procOpts.unwrapMargin = floor(obj.procOpts.unwrapMarginOrg * rf);   % COMP

        if isempty(obj.procOpts.compRectOrg)
            [Ny, Nx] = size(obj.imgData.refRaw);
            obj.procOpts.compRectOrg = [1, 1, Nx - 1, Ny - 1];
        end

        if ~isempty(obj.imgData.refRaw)
            obj.imgData.refScaled = FtpSolver.shrinkArr(obj.imgData.refRaw, rf);
        end

        compRectOrg = round(obj.procOpts.compRectOrg);
        if isfield(obj.imgData, 'refRaw') && ~isempty(obj.imgData.refRaw)
            [NyRaw, NxRaw] = size(obj.imgData.refRaw);
            compRectOrg(1) = max(1, compRectOrg(1));
            compRectOrg(2) = max(1, compRectOrg(2));
            if (compRectOrg(1) + compRectOrg(3)) > NxRaw
                compRectOrg(3) = NxRaw - compRectOrg(1);
            end
            if (compRectOrg(2) + compRectOrg(4)) > NyRaw
                compRectOrg(4) = NyRaw - compRectOrg(2);
            end

            obj.procOpts.compRectOrg = compRectOrg;
        end

        [NyScaled, NxScaled] = size(obj.imgData.refScaled);
        compRect = round(compRectOrg * rf);
        compRect(1:2) = max(1, compRect(1:2));
        compRect(3) = min(NxScaled - compRect(1), compRect(3));
        compRect(4) = min(NyScaled - compRect(2), compRect(4));
        obj.procOpts.compRect = compRect;

        % the dimensions of the resized and cropped reference image are
        % required to initialize arrays
        % obj.imgData.ref is reinitialized in preprocessRefImage()
        obj.imgData.ref = imcrop(obj.imgData.refScaled, obj.procOpts.compRect);
        stackSize = FtpSolver.shrunkArrSize(size(obj.imgData.ref), rf_o);

        % An empty output rectangle is filled one unwrap margin inside the
        % computational domain; a non-empty one is left as it is. While the
        % margin is unknown (fringe period not yet auto-detected) it stays
        % empty and the full domain stands in for the derived rectangle.
        if isempty(obj.procOpts.outputRectOrg) && ~isempty(obj.procOpts.unwrapMarginOrg)
            obj.procOpts.outputRectOrg = obj.marginOutputRect(0);
        end
        outputRectOrg = obj.procOpts.outputRectOrg;
        if isempty(outputRectOrg)
            outputRectOrg = [1 1 compRectOrg(3) compRectOrg(4)];
        end
        
        s = rf*rf_o;
        firstInd = ceil(FtpSolver.rescaleCoord(outputRectOrg(1:2), s));
        lastInd  = floor(FtpSolver.rescaleCoord(outputRectOrg(1:2) + outputRectOrg(3:4), s));
        outputRect = [firstInd, lastInd - firstInd];

        outputRect(1:2) = max(1, outputRect(1:2));
        outputRect(3) = min(stackSize(2) - outputRect(1), outputRect(3));
        outputRect(4) = min(stackSize(1) - outputRect(2), outputRect(4));
        obj.procOpts.outputRect = outputRect;

        obj.placeCorrectionLines();

        [Ny, Nx] = size(obj.imgData.refRaw);
        % initialize coordinate mesh
        if isfield(obj.worldCoords.mesh, 'xOrg')
            xOrg = obj.worldCoords.mesh.xOrg;
            yOrg = obj.worldCoords.mesh.yOrg;
        else
            x0 = obj.worldCoords.scaling.X.Offset;
            y0 = obj.worldCoords.scaling.Y.Offset;
            xSlopeOrg = obj.worldCoords.scaling.X.SlopeOrg;
            ySlopeOrg = obj.worldCoords.scaling.Y.SlopeOrg;

            [xOrg, yOrg] = meshgrid(x0 + xSlopeOrg*(0:Nx-1), ...
                                    y0 + ySlopeOrg*(0:Ny-1));
        end
        
        xComp = FtpSolver.shrinkArr(xOrg, rf, 'bilinear', Antialiasing=false);
        yComp = FtpSolver.shrinkArr(yOrg, rf, 'bilinear', Antialiasing=false);
        xComp = imcrop(xComp, obj.procOpts.compRect);
        yComp = imcrop(yComp, obj.procOpts.compRect);

        obj.worldCoords.mesh.x = FtpSolver.shrinkArr(xComp, rf_o, 'bilinear', ...
            Antialiasing=false);
        obj.worldCoords.mesh.y = FtpSolver.shrinkArr(yComp, rf_o, 'bilinear', ...
            Antialiasing=false);

        % check if pinhole calibration model is available
        if isfield(obj.cameraCalib, 'pTransform')
            [xMeshPixel, yMeshPixel] = meshgrid(1:Nx, 1:Ny);
            pTransform = obj.cameraCalib.pTransform;
            RB = obj.cameraCalib.scaling.imageRB;
            u = xMeshPixel + RB.XWorldLimits(1) - 0.5;
            v = yMeshPixel + RB.YWorldLimits(1) - 0.5;
            pixelsOrg = pTransform.transformPointsInverse([u(: ) v(:)]);

            xPixelOrg = reshape(pixelsOrg(:,1), size(u));
            yPixelOrg = reshape(pixelsOrg(:,2), size(v));

            xPixelComp = FtpSolver.shrinkArr(xPixelOrg, rf, 'bilinear', Antialiasing=false);
            yPixelComp = FtpSolver.shrinkArr(yPixelOrg, rf, 'bilinear', Antialiasing=false);

            xPixelComp = imcrop(xPixelComp, obj.procOpts.compRect);
            yPixelComp = imcrop(yPixelComp, obj.procOpts.compRect);

            obj.worldCoords.mesh.xPixel = FtpSolver.shrinkArr(xPixelComp, rf_o, ...
                'bilinear', Antialiasing=false);
            obj.worldCoords.mesh.yPixel = FtpSolver.shrinkArr(yPixelComp, rf_o, ...
                'bilinear', Antialiasing=false);
        end

        % refresh the auto-selected phase-correction peak
        obj.refreshAutoPeak();
    end

    function rect = marginOutputRect(obj, offset)
    % Output rectangle placed unwrap margin + offset inside the
    % computational domain, in RAW pixels relative to compRectOrg.
    % Along an axis too short to hold the inset (1-D data) no inset is
    % applied.
        inset  = obj.procOpts.unwrapMarginOrg + offset;     % [x y]
        extent = obj.procOpts.compRectOrg(3:4);
        inset  = inset .* (extent + 1 > 2*inset);
        rect   = [inset + 1, extent - 2*inset];
    end

    function placeCorrectionLines(obj)
        compRectOrg = obj.procOpts.compRectOrg;
        numSamples = obj.phaseCorrOpts.numSamples;
        if strcmpi(obj.fringe.normalAxis, 'Y')
            targetInds = round(linspace(compRectOrg(1), compRectOrg(1) + compRectOrg(3), numSamples + 2));
            obj.phaseCorrOpts.lineInds = unique(targetInds(2:end - 1))';
        else                                                    % normal vector to pattern is parallel to X axis
            targetInds = round(linspace(compRectOrg(2), compRectOrg(2) + compRectOrg(4), numSamples + 2));
            obj.phaseCorrOpts.lineInds = unique(targetInds(2:end - 1))';
        end
    end

    function [rowInds, colInds] = outputInds(obj)
    % Row and column indices of the OUTPUT domain specified in STACK-frame pixel coordinates.
        r = round(obj.procOpts.outputRect);
        [Ny, Nx] = size(obj.worldCoords.mesh.x);
        rowInds = r(2) : min(Ny, r(2) + r(4));
        colInds = r(1) : min(Nx, r(1) + r(3));
    end

    function createResultFile(obj, quantity, frameSize, timesteps)
    % Create an empty result file for one quantity, replacing any old one.
    %   The dataset is single precision and is not compressed. Attributes
    %   record the units, the first and last timesteps of the run, the
    %   number of frames written so far and the order of the array
    %   dimensions. A second dataset, /timesteps, holds the timestep of
    %   each frame.
        folder = obj.caseFolder();
        if ~isfolder(folder)
            mkdir(folder)
        end
        path = obj.resultFilePath(quantity);
        if isfile(path)
            delete(path)
        end

        dataset = "/" + quantity;
        h5create(path, dataset, [frameSize, numel(timesteps)], 'Datatype', 'single');
        h5create(path, "/timesteps", numel(timesteps));
        h5write(path, "/timesteps", timesteps(:));

        stats = FtpSolver.defaultStats();
        if quantity == "elevation"
            units = "mm";
            obj.elevData.stats = stats;
        else
            units = "rad";
            obj.phaseData.stats = stats;
        end
        h5writeatt(path, dataset, "units", units);
        h5writeatt(path, dataset, "firstTimestep", timesteps(1));
        h5writeatt(path, dataset, "lastTimestep", timesteps(end));
        h5writeatt(path, dataset, "framesWritten", 0);
        h5writeatt(path, dataset, "dimensionOrder", "MATLAB: [row, column, frame]. " + ...
            "Row-major readers such as h5py: [frame, column, row].");
        obj.writeFieldStats(quantity, stats);
    end

    function writeFrames(obj, quantity, frameBlock, firstFrame)
    % Write a block of frames into a result file and record the progress.
    %  Writes the N frames in frameBlock to frames firstFrame to
    %  firstFrame + N - 1 of the result file, which must already exist
    %  (createResultFile).
        path = obj.resultFilePath(quantity);
        dataset = "/" + quantity;
        h5write(path, dataset, frameBlock, [1 1 firstFrame], size(frameBlock, 1:3));

        if quantity == "elevation"
            stats = FtpSolver.addToStats(obj.elevData.stats, frameBlock);
            obj.elevData.stats = stats;
        else
            stats = FtpSolver.addToStats(obj.phaseData.stats, frameBlock);
            obj.phaseData.stats = stats;
        end
        obj.writeFieldStats(quantity, stats);
        h5writeatt(path, dataset, "framesWritten", firstFrame + size(frameBlock, 3) - 1);
    end

    function writeFieldStats(obj, quantity, stats)
    % Write the mean and standard deviation in stats to a result file.
    %   Both are NaN if no valid value has been written.
        if stats.count == 0
            stats.mean = NaN;
        end
        path = obj.resultFilePath(quantity);
        dataset = "/" + quantity;
        h5writeatt(path, dataset, "mean", stats.mean);
        h5writeatt(path, dataset, "std", sqrt(stats.sumSqDev/stats.count));
    end

    function checkResultFile(obj, quantity)
    % Warn if a result file is missing or unfinished.
        path = obj.resultFilePath(quantity);
        if ~isfile(path)
            warning("Result file %s is missing. Run solve() first.", path)
            return
        end
        nFrames = numel(h5read(path, "/timesteps"));
        framesWritten = h5readatt(path, "/" + quantity, "framesWritten");
        if framesWritten < nFrames
            warning("%s holds %d of %d frames; the run did not finish.", ...
                path, framesWritten, nFrames)
        end
    end

    function quantities = storedQuantities(obj)
    % Names of the result quantities written to file: "elevation", "phase".
        quantities = strings(1, 0);
        if obj.outputConfig.elevStorage
            quantities(end + 1) = "elevation";
        end
        if obj.outputConfig.phaseStorage
            quantities(end + 1) = "phase";
        end
    end

    function folder = caseFolder(obj)
    % Folder that this case's files are written to: <saveFolder>/<caseID>.
        if strlength(obj.outputConfig.saveFolder) == 0
            error("No save folder set. Call setSaveFolder(folder) first.")
        end
        folder = fullfile(obj.outputConfig.saveFolder, obj.caseID);
    end

    function path = resultFilePath(obj, quantity)
    % Path of the result file of one quantity.
        path = fullfile(obj.caseFolder(), obj.caseID + "_" + quantity + ".h5");
    end

    function writeCoordinateMesh(obj)
    % Save the world coordinates (mm) of the result arrays.
        [xMesh, yMesh] = obj.outputCoordinates();
        filePath = fullfile(obj.caseFolder(), "coordinateMesh.mat");

        units = 'mm';
        save(filePath, 'units', '-v7.3');

        [ny, nx] = size(xMesh);
        chunks = struct('xMesh', [ny, min(64, nx)], ...
            'yMesh', [min(64, ny), nx]);
        meshes = struct('xMesh', xMesh, 'yMesh', yMesh);
        for name = ["xMesh", "yMesh"]
            dataset = "/" + name;
            h5create(filePath, dataset, size(meshes.(name)), Deflate=6, ...
                ChunkSize=chunks.(name));
            h5write(filePath, dataset, meshes.(name));
            h5writeatt(filePath, dataset, "MATLAB_class", 'double');
        end
    end

    function writeDiagnostics(obj)
    % Save diagnostics to a .mat file.
        flaggedRegions = obj.diagnostics.flaggedRegions;
        phaseCorrectionFailures = obj.diagnostics.phaseCorrectionFailures;
        timesteps = obj.diagnostics.timesteps;
        rectFormat = ['Each row of rects is [x y width height] in pixel ' ...
            'coordinates of the result arrays (x = column, y = row), in the ' ...
            'regionprops BoundingBox convention: a box covers columns ' ...
            'x+0.5 to x+width-0.5 and rows y+0.5 to y+height-0.5. timestep ' ...
            'is the frame index in the dataset. Frame k of the result files ' ...
            'is timesteps(k).'];
        candidateFormat = ['candidates in phaseCorrectionFailures holds ' ...
                           'whole-2*pi jump counts, one per sample '...
                           'point (temporal) or per correction line ' ...
                           '(spatial, in lineInds order), with NaN ' ...
                           'where unusable.'];
        save(fullfile(obj.caseFolder(), obj.caseID + "_diagnostics.mat"), ...
                            'flaggedRegions', 'rectFormat', ...
                            'phaseCorrectionFailures', 'candidateFormat', ...
                            'timesteps')
    end

    function writeLog(obj)
    % Write the solver settings and a run summary to <caseID>_log.txt.
        sections = cell(0, 2);

        % ---- run ----
        timesteps = obj.diagnostics.timesteps;
        nFrames = numel(timesteps);
        solveTime = obj.diagnostics.solveTime;
        nFlaggedFrames = numel(obj.diagnostics.flaggedRegions);
        entries = {
            "Timesteps solved",              FtpSolver.timestepText(timesteps)
            "Number of frames",              nFrames
            "Processing time (s)",           round(solveTime, 1)
            };
        if ~isempty(solveTime)
            entries(end + 1, :) = {"Time per frame (s)", ...
                            round(solveTime/nFrames, 3, "significant")};
        end
        entries(end + 1, :) = {"Frames with phase correction failures", ...
            numel(obj.diagnostics.phaseCorrectionFailures)};
        entries(end + 1, :) = {"Frames with flagged regions", nFlaggedFrames};
        entries(end + 1, :) = {"Workers (0 = none)", obj.procOpts.nWorkers};
        sections(end + 1, :) = {"Run", entries};

        % ---- input ----
        entries = {
            "Reference image",          obj.source.refPath
            "Data",                     obj.source.dataPath
            "Data format",              obj.source.dataFormat
            "Frames available",         obj.source.fullRange
            "Data camera index",        obj.source.dataCamInd
            "Reference camera index",   obj.source.refCamInd
            };
        sections(end + 1, :) = {"Input", entries};

        % ---- camera calibration ----
        calib = obj.cameraCalib;
        entries = {"Type", calib.type};
        if ~strcmpi(calib.type, "none")
            entries(end + 1, :) = {"File", calib.path};
            if endsWith(calib.path, ".xml", 'IgnoreCase', true)
                entries(end + 1, :) = {"Camera index", calib.camInd};
            end
        end
        entries(end + 1, :) = {"Image rotation (deg)", obj.procOpts.imgRotAngle};
        entries(end + 1, :) = {"mm per pixel (RAW)", obj.worldCoords.scaling.mmPerPixelOrg};
        sections(end + 1, :) = {"Camera calibration", entries};

        % ---- fringe pattern ----
        entries = {
            "Period (RAW px)",      obj.fringe.periodOrg
            "Normal axis",          obj.fringe.normalAxis
            "Tilt angle (deg)",     obj.fringe.tiltAngle
            };
        sections(end + 1, :) = {"Fringe pattern", entries};

        % ---- geometry ----
        entries = {
            "Computational domain [x y w h] (RAW px)",  obj.procOpts.compRectOrg
            "Output domain [x y w h] (RAW px, relative to computational domain)", ...
                obj.procOpts.outputRectOrg
            "Resize factor",                             obj.procOpts.resizeFactor
            "Output resize factor",                      obj.procOpts.resizeFactorOutput
            };
        if isstruct(obj.worldCoords.mesh) && isfield(obj.worldCoords.mesh, 'x')
            [rowInds, colInds] = obj.outputInds();
            entries(end + 1, :) = {"Result array size [rows cols]", ...
                [numel(rowInds), numel(colInds)]};
        end
        sections(end + 1, :) = {"Geometry", entries};

        % ---- preprocessing ----
        nBurnt = nnz(obj.procOpts.burntPixelMask);
        interpWeights = obj.procOpts.burntPixelWeights;
        entries = {
            "DC subtraction",                                   obj.procOpts.dcSubtraction
            "Reference image smoothing",                        obj.procOpts.refImgSmoothing
            "Discard threshold (mean intensity)",               obj.procOpts.discardThreshold
            "Burnt pixels",                                     nBurnt
            "Burnt pixel interpolation weights (vertical, horizontal)",   interpWeights
            };

        entries(end + 1, :) = {"Parallax correction", obj.procOpts.parallaxCorrection};
        sections(end + 1, :) = {"Preprocessing", entries};

        % ---- demodulation ----
        demod = obj.demodOpts;
        entries = {"Method", demod.method};
        if strcmpi(demod.method, "fourier")
            entries(end + 1, :) = {"Filter radius across the fringes (fraction of carrier)", demod.filterWidthFrac};
            entries(end + 1, :) = {"Filter aspect ratio (along/across)", demod.filterAspectRatio};
        else
            entries = [entries; {
                "Wavelengths [min max] (RAW px)",   demod.waveletWavelengths
                "Divisions",                        demod.waveletDivisions
                "Scales (COMP px)",                 demod.waveletScales
                "Angles (deg)",                     demod.waveletAngles
                "Morlet sigma",                     demod.waveletSigma
                "Morlet gamma",                     demod.waveletGamma
                }];
        end
        sections(end + 1, :) = {"Demodulation", entries};

        % ---- unwrapping ----
        entries = {
            "Unwrapping",               obj.procOpts.unwrapping
            "Margin [x y] (RAW px)",    obj.procOpts.unwrapMarginOrg
            };

        if obj.procOpts.unwrapping
            entries(end + 1, :) = {"Padding around residue boxes (periods)", ...
                obj.procOpts.faultDetection.flagPaddingPeriods};
        end
        sections(end + 1, :) = {"Unwrapping", entries};

        % ---- phase correction ----
        pCorr = obj.phaseCorrOpts;
        entries = {"Method", pCorr.method};
        if strcmpi(pCorr.method, "temporal")
            entries(end + 1, :) = {"Sample points", pCorr.numSamples};
        elseif strcmpi(pCorr.method, "spatial")
            entries = [entries; {
                "Correction lines requested",                   pCorr.numSamples
                "Tracked peak",                                 pCorr.trackedPeakInd
                "Start edge",                                   pCorr.startEdge
                "Tracked peak clearance (periods)",             pCorr.peakClearance
                "Minimum peak height (fraction of median)",     pCorr.peakMinFrac
                "Minimum peak prominence (fraction of range)",  pCorr.peakPromFrac
                "Correction lines (RAW px)",                    pCorr.lineInds
                }];
        end
        sections(end + 1, :) = {"Phase correction", entries};

        % ---- elevation model ----
        model = obj.elevModel;
        entries = {"Type", model.type};
        if strcmpi(model.type, "takeda")
            entries = [entries; {"L (mm)", model.L; "d (mm)", model.d}];
        elseif strcmpi(model.type, "polynomial")
            if isfield(model, 'path')
                entries(end + 1, :) = {"Calibration file", model.path};
            else
                entries(end + 1, :) = {"Calibration file", "none (fitted in this session, not saved)"};
            end
            if model.poly.pixelwise
                entries(end + 1, :) = {"Coefficients", "pixelwise"};
            else
                entries(end + 1, :) = {"Coefficients", "smoothed (second-order surfaces)"};
            end
            if ~isempty(model.poly.coeffMatOrg)
                entries(end + 1, :) = {"Polynomial order", size(model.poly.coeffMatOrg, 3) - 1};
            end
        end
        sections(end + 1, :) = {"Elevation model", entries};

        % ---- output ----
        entries = {
            "Elevation stored",     obj.outputConfig.elevStorage
            "Phase stored",         obj.outputConfig.phaseStorage
            "Streamed to disk",     obj.outputConfig.streaming
            };
        if obj.outputConfig.streaming
            entries(end + 1, :) = {"Buffer length (frames)", obj.outputConfig.bufferLength};
        end
        entries(end + 1, :) = {"Save folder", obj.outputConfig.saveFolder};
        sections(end + 1, :) = {"Output", entries};

        % ---- format, names aligned within each section ----
        solverFile = string(which("FtpSolver"));
        solverInfo = dir(solverFile);
        txt = [
            "FtpSolver log, case " + obj.caseID
            "Written:     " + string(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"))
            "MATLAB:      " + string(version)
            "Solver file: " + solverFile + " (modified " ...
                + string(datetime(solverInfo.datenum, "ConvertFrom", "datenum", ...
                "Format", "yyyy-MM-dd HH:mm")) + ")"
            ];
        for s = 1:size(sections, 1)
            txt(end + 1) = "";
            txt(end + 1) = "[" + sections{s, 1} + "]";
            entries = sections{s, 2};
            nameWidth = max(strlength(string(entries(:, 1)))) + 2;
            for e = 1:size(entries, 1)
                txt(end + 1) = "  " + pad(entries{e, 1} + ":", nameWidth) ...
                    + FtpSolver.logValue(entries{e, 2});
            end
        end

        writelines(txt, fullfile(obj.caseFolder(), obj.caseID + "_log.txt"));
    end

    function [phaseCrop, heightVec, weights, geom] = ...
            prepareCalibrationData(obj, heightVec, excludeHeights, weights)
    % Check and trim the calibration data and compute the calibration-region geometry.
    %
    %   Outputs:
    %     phaseCrop - phase stack restricted to the calibration region and
    %                 to the retained heights (range applied, excluded and
    %                 zero heights removed)
    %     heightVec - matching column vector of heights
    %     weights   - matching column vector of fit weights
    %     geom      - geometry struct: calibRect (crop frame), rawRect (RAW
    %                 frame), embedRows/embedCols, pixel meshes, compRect,
    %                 rawSize

        if obj.procOpts.resizeFactor ~= 1 || obj.procOpts.resizeFactorOutput ~= 1
            error("Run solve() with resizeFactor and resizeFactorOutput set to 1")
        end
        if size(obj.phaseData.stack, 3) ~= length(heightVec)
            error("Size of phase array incompatible with length of heightVec.")
        end

        heightVec = heightVec(~excludeHeights);
        heightVec = heightVec(:);
        weights   = weights(~excludeHeights);
        weights   = weights(:);

        % crop interior inside the unwrap margin
        mg       = obj.procOpts.unwrapMargin;      % [mX mY], COMP (= RAW when rf = 1)
        compRect = obj.procOpts.compRect;

        geom.compRect  = compRect;
        geom.calibRect = [mg + 1, compRect(3:4) - 2*mg];              % crop frame
        geom.rawRect   = [compRect(1:2) + mg, compRect(3:4) - 2*mg];  % RAW frame
        geom.embedRows = geom.rawRect(2) : geom.rawRect(2) + geom.rawRect(4);
        geom.embedCols = geom.rawRect(1) : geom.rawRect(1) + geom.rawRect(3);

        [Ny, Nx] = size(obj.imgData.refRaw);
        geom.rawSize = [Ny, Nx];
        [geom.pMeshX, geom.pMeshY] = meshgrid(1:Nx, 1:Ny);
        geom.pMeshX_crop = imcrop(geom.pMeshX, geom.rawRect);
        geom.pMeshY_crop = imcrop(geom.pMeshY, geom.rawRect);

        % crop the phase stack to region
        calibRect3 = [geom.calibRect(1:2), 1, geom.calibRect(3:4), ...
                      size(obj.phaseData.stack, 3) - 1];
        phaseCrop  = imcrop3(obj.phaseData.stack, calibRect3);
        phaseCrop(:,:,excludeHeights) = [];

        % drop zero height (reference) if present
        zeroInd = find(heightVec == 0);
        heightVec(zeroInd) = [];
        weights(zeroInd)   = [];
        phaseCrop(:,:,zeroInd) = [];
    end

    function cLims = plotCalibrationDiagnostics(obj, phaseCrop, elevCrop, ...
            fitPhase, fitHeight, heightVec, calibRect, figTitle, cLims)
        % Plot calibration diagnostics for one set of coefficients.
        %
        %   Layout (2x4, column-major): mean absolute error vs height with std
        %   bars; center-pixel phase-height data and fitted curve; four error
        %   maps at evenly spaced heights. Pass cLims = {} on the first call to
        %   capture color limits; pass the returned cLims on the second call so
        %   both figures share them.

        % errors over the calibration region
        errorMat = elevCrop - reshape(heightVec, 1, 1, []);
        errVec   = squeeze(mean(abs(errorMat), [1 2]));
        stdVec   = squeeze(std(errorMat, 0, [1 2]));

        % center-pixel fit curve
        midY = floor((size(phaseCrop, 1) + 1) / 2);
        midX = floor((size(phaseCrop, 2) + 1) / 2);
        phaseSample = squeeze(phaseCrop(midY, midX, :));

        % world coordinates of the calibration region
        X = imcrop(obj.worldCoords.mesh.x, calibRect);
        Y = imcrop(obj.worldCoords.mesh.y, calibRect);

        % plot
        figure('Units', 'normalized', 'Position', [0.1 0.1 0.8 0.8])
        tHndl = tiledlayout(2, 4, 'TileIndexing', 'columnmajor');
        txt = title(tHndl, figTitle);
        txt.FontSize = 18;

        % Mean absolute error vs height
        nexttile([1 2])
        errorbar(heightVec, errVec, stdVec, '-o', 'linewidth', 1.5);
        xlim([min(heightVec) - 2, max(heightVec) + 2])
        xlabel("Height (mm)")
        ylabel("Mean absolute error (mm)")
        set(gca, 'fontsize', 15)

        % Center-pixel calibration curve
        nexttile([1 2])
        plot(phaseSample, heightVec, 'x', 'linewidth', 1.5)
        hold on
        plot(fitPhase, fitHeight, 'linewidth', 1)
        hold off
        xlim([min(fitPhase) - 1, max(fitPhase) + 1])
        xlabel("\Delta\phi (rad)")
        ylabel("Height (mm)")
        set(gca, 'fontsize', 15)
        legend('Measurements', 'Model', 'Location', "best")

        % Error maps at four heights, color limits shared across figures
        nMaps = min(4, numel(heightVec));
        showErrInd = unique(round(linspace(1, numel(heightVec), nMaps)));
        applyLims = ~isempty(cLims);
        for k = 1:numel(showErrInd)
            nexttile
            imagesc(X(1,:), Y(:,1), errorMat(:,:, showErrInd(k)))
            set(gca, 'fontsize', 15)
            cbHndl = colorbar;
            cbHndl.Label.String = 'Error (mm)';
            if applyLims
                clim(cLims{k});
            else
                cLims{k} = cbHndl.Limits;
            end
            xlabel('X (mm)')
            ylabel('Y (mm)')
            title(sprintf('H = %.2f mm', heightVec(showErrInd(k))))
        end
    end

    function [dataArray, xMesh, yMesh, meshUnits, timesteps] = ...
                    animationData(obj, timesteps, opts)
        % Frames and coordinates shown by animate and exportVideo.
        %   data     - opts.data of the caller: {array} or {array, xMesh, yMesh};
        %              {} uses the stored result instead
        %   quantity - "elevation" or "phase", the stored result to use when data is {}
        %   Empty timesteps means every available frame.
        
        data = opts.data;
        quantity = opts.quantity;
        meshUnits = "(mm)";
        if ~isempty(data)
            dataArray = data{1};
            if isempty(timesteps)
                timesteps = 1:size(dataArray, 3);
            end
            FtpSolver.checkTimesteps(timesteps, size(dataArray, 3));
            dataArray = dataArray(:, :, timesteps);
            if numel(data) > 1
                xMesh = data{2};
                yMesh = data{3};
            else
                [xMesh, yMesh] = meshgrid(1:size(dataArray, 2), 1:size(dataArray, 1));
                meshUnits = "(pixels)";
            end
        end

        if isempty(data)
            showAll = isempty(timesteps);
            [dataArray, timesteps] = obj.outputSubarray(quantity, timesteps);
            [xMesh, yMesh] = obj.outputCoordinates();

            if isempty(dataArray)
                error("No %s data to show. Call setStoredOutputs(%s=true) and run " + ...
                    "solve().", quantity, quantity)
            end

            if showAll && obj.outputConfig.streaming ...
                    && numel(timesteps) < numel(obj.diagnostics.timesteps)
                warning("Streaming is on, so only the last buffer (timesteps %s) " + ...
                    "is in memory and shown. Use FtpSolver.readData() " + ...
                    "to read other frames from the result file.", ...
                    FtpSolver.timestepText(timesteps))
            end
        end

        % check for nan frames and interpolate
        if opts.fillNanFrames
            probeVec = dataArray(floor(end/2), floor(end/2), :);
            nanTimes = find(isnan(probeVec));
            nanTimes(nanTimes == 1) = [];
            nanTimes(nanTimes == size(dataArray, 3)) = [];

            for i = 1:length(nanTimes)
                n = nanTimes(i);
                w = (timesteps(n) - timesteps(n - 1)) / (timesteps(n + 1) - timesteps(n - 1));
                dataArray(:,:,n) = (1 - w)*dataArray(:,:,n - 1) + w*dataArray(:,:,n + 1);
            end
        end

        if ~isempty(opts.subtractConst)
            dataArray = dataArray - opts.subtractConst;
        end

        if opts.subtractPlane
            dataArray = obj.subtractPlane(dataArray);
        end

        if opts.subtractMean
            dataArray = dataArray - mean(dataArray, 3, 'omitmissing');
        end

        if opts.smoothing
            dataArray = imgaussfilt(dataArray, opts.smoothingSigma);
        end
    end

    function overlayDomainRectangles(obj, ax)
        % Draw the domains on axes showing a rectified full-resolution image.
        %  Shades the unwrap margin, whose pixels are NaN in the results,
        %  in blue, and outlines the computational domain (red) and the
        %  output domain (green). Does nothing if no computational domain
        %  is set.
        compRectOrg = obj.procOpts.compRectOrg;
        if isempty(compRectOrg)
            return
        end
    
        textFontSize = 14;
    
        % pixel-edge boundary [left top right bottom] of the computational
        % domain, whose pixel centers run from x0 to x0 + w
        outer = [compRectOrg(1:2) - 0.5, compRectOrg(1:2) + compRectOrg(3:4) + 0.5];
    
        % margin in RAW pixels; none along an axis too short to hold it
        % (1-D data), as in marginOutputRect
        mg = obj.procOpts.unwrapMarginOrg;     % [mX mY]
        if isempty(mg)
            mg = [0 0];
        end
        extent = compRectOrg(3:4);
        mg = mg .* (extent + 1 > 2*mg);
        inner = outer + [mg, -mg];
    
        % margin band: four strips between the outer and inner boundaries
        vertices = [outer(1) outer(2); outer(3) outer(2); outer(3) outer(4); outer(1) outer(4)
                    inner(1) inner(2); inner(3) inner(2); inner(3) inner(4); inner(1) inner(4)];
        faces = [1 2 6 5      % top
                 2 3 7 6      % right
                 3 4 8 7      % bottom
                 4 1 5 8];    % left
        patch(ax, 'Faces', faces, 'Vertices', vertices, 'FaceColor', 'b', ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none');
    
        rectangle(ax, 'Position', [outer(1:2), outer(3:4) - outer(1:2)], ...
            'EdgeColor', 'r', 'LineWidth', 2);
    
        hasOutput = ~isempty(obj.procOpts.outputRectOrg);
        if hasOutput
            outputRectOrg = obj.procOpts.outputRectOrg;
            firstPixel = compRectOrg(1:2) + outputRectOrg(1:2) - 1;   % absolute
            outputEdges = [firstPixel - 0.5, outputRectOrg(3:4) + 1];
            rectangle(ax, 'Position', outputEdges, 'EdgeColor', 'g', 'LineWidth', 1.5);
        end
    
        text(ax, outer(1), outer(2), 'Computational domain ', ...
            'Color', 'r', 'FontSize', textFontSize, 'VerticalAlignment', 'bottom');
        text(ax, inner(3), inner(2), 'Unwrap margin ', ...
            'Color', 'b', 'FontSize', textFontSize, ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
        if hasOutput
            text(ax, outputEdges(1), outputEdges(2) + outputEdges(4), ...
                ' Output domain ', 'Color', 'g', 'FontSize', textFontSize, ...
                'VerticalAlignment', 'bottom');
        end
end
end

%% ----------- Property initialization and static helpers -----------
methods (Access = private, Static)
    function output = defaultSource()
        output.dataPath   = "";
        output.dataFormat = "";
        output.frameFiles = strings(0, 1);
        output.refPath    = "";
        output.fullRange  = [];
        output.dataCamInd = 1;
        output.refCamInd  = 1;
    end

    function output = defaultImgData()
        output.refRaw       = [];
        output.refScaled    = [];
        output.ref          = [];
        output.stack        = [];
        output.timesteps    = [];   % timestep of each frame in stack
    end

    function output = defaultPhaseData()
        output.stack            = [];
        output.timesteps        = [];   % timestep of each frame in stack
        output.stats            = FtpSolver.defaultStats();
        output.refComplexCoeffs = [];
        output.bandpassFilter   = [];
        output.fourierPadding   = [0, 0];
        output.waveletFilters   = [];
        output.waveletPadding   = 0;
    end

    function output = defaultElevData()
        output.stack     = [];
        output.timesteps = [];  % timestep of each frame in stack
        output.stats     = FtpSolver.defaultStats();
    end

    function output = defaultStats()
    % Running statistics of the frames written to a result file.
        output.count    = 0;    % number of values, without NaN
        output.mean     = 0;
        output.sumSqDev = 0;    % sum of squared deviations from the mean
    end

    function output = defaultFringe()
        output.normalVec    = [];
        output.normalAxis   = "";
        output.periodOrg    = [];
        output.period       = [];
        output.tiltAngle    = [];
    end

    function output = defaultDemodOpts()
        output.method               = "fourier";
        output.waveletScales        = [];
        output.waveletAngles        = 0;
        output.waveletWavelengths   = [];   % [min max], RAW px
        output.waveletDivisions     = [];
        output.waveletSigma         = 0.65;
        output.waveletGamma         = 0.6;
        output.filterWidthFrac      = 0.4;
        output.filterAspectRatio    = 1;
    end

    function output = defaultPhaseCorrOpts()
        output.method           = "temporal";
        output.lineInds         = [];
        output.startEdge        = "left";
        output.numSamples       = 9;
        output.peakClearance    = 2.5;
        output.trackedPeakInd   = [];
        output.peakPromFrac     = 1/4;
        output.peakMinFrac      = 1/3;
    end

    function output = defaultProcOpts()
        output.timesteps            = []; % timesteps to process
        output.unwrapping           = true;
        output.unwrapMarginOrg      = []; % [marginX marginY], RAW frame
        output.unwrapMargin         = []; % [marginX marginY], COMP frame
        output.imgRotAngle          = 0;  % in degrees and positive clockwise
        output.parallaxCorrection   = false;
        output.discardThreshold     = [];
        output.dcSubtraction        = true;
        output.refImgSmoothing      = false;
        output.burntPixelMask       = [];
        output.burntPixelWeights    = [1 1];
        output.burntPixelStruct     = [];
        output.compRectOrg          = [];
        output.compRect             = [];
        output.outputRectOrg        = [];
        output.outputRect           = [];
        output.resizeFactor         = 1;
        output.resizeFactorOutput = 0.5;
        output.nWorkers             = 0;    % frames processed at the same time; 0 = no workers
        output.readAhead            = [];   % frames read ahead of the workers; [] = nWorkers

        % fault repair and flagging in unwrapAndFlag
        output.faultDetection.flagPaddingPeriods = 1.5;     % padding (fringe periods) around the residue boxes in the flagged regions
    end

    function output = defaultCameraCalib()
        output.type         = "none";
        output.path         = "";
        output.X.Unit       = 'pixel';
        output.X.SlopeOrg   = 1;
        output.X.Offset     = 0;
        output.Y.Unit       = 'pixel';
        output.Y.SlopeOrg   = 1;
        output.Y.Offset     = 0;
    end

    function output = defaultWorldCoords()
        output.mesh                     = [];
        output.scaling.X.SlopeOrg       = NaN;
        output.scaling.X.Offset         = 0;
        output.scaling.Y.SlopeOrg       = NaN;
        output.scaling.Y.Offset         = 0;
        output.scaling.mmPerPixelOrg    = NaN;
    end

    function output = defaultElevModel()
        output.type = 'none';
    end

    function output = defaultOutputConfig()
        output.phaseStorage             = false;
        output.imageStorage             = false;
        output.elevStorage              = true;
        output.reportProgressEnabled    = true;
        output.streaming                = false;
        output.bufferLength             = 1000;
        output.saveFolder               = "";
    end

    function output = defaultDiagnostics()
    output.phaseCorrectionFailures = struct('timestep', {}, 'candidates', {});
        output.flaggedRegions = struct('timestep', {}, 'rects', {});
        output.solveTime = [];
        output.timesteps = [];  % timesteps of the last run, procOpts.timesteps may have changed since
    end

    function checkPinholeVariables(calib, calibPath)
    % Throw an error if a .mat camera calibration lacks what the solver needs.
    %   calib - struct returned by load()
        missingVars = setdiff(["intrinsics", "extrinsics"], fieldnames(calib));
        if ~isempty(missingVars)
            error("The camera calibration %s has no variable named %s. It " + ...
                "must hold intrinsics (cameraIntrinsics) and extrinsics " + ...
                "(rigidtform3d).", calibPath, join(missingVars, " or "))
        end
        % a cameraParameters object has the same intrinsic properties
        if ~isa(calib.intrinsics, 'cameraIntrinsics') ...
                && ~isa(calib.intrinsics, 'cameraParameters')
            error("intrinsics in %s is a %s. It must be a cameraIntrinsics " + ...
                "object.", calibPath, class(calib.intrinsics))
        end
        if ~isa(calib.extrinsics, 'rigidtform3d')
            error("extrinsics in %s is a %s. It must be a rigidtform3d " + ...
                "object.", calibPath, class(calib.extrinsics))
        end
        if isempty(calib.intrinsics.ImageSize)
            error("intrinsics in %s has no ImageSize.", calibPath)
        end
        % distortPixels applies at most three radial coefficients
        if numel(calib.intrinsics.RadialDistortion) > 3
            error("intrinsics in %s has %d radial distortion coefficients. " + ...
                "At most three are supported.", calibPath, ...
                numel(calib.intrinsics.RadialDistortion))
        end
    end

    function [xd, yd] = distortPixels(intrinsics, x, y)
    % Apply the lens distortion of a cameraIntrinsics object to pixel coordinates.
    %   (x, y) are one-based pixel coordinates in the undistorted image,
    %   (xd, yd) the corresponding coordinates in the raw camera image.
    %   Radial (two or three coefficients) and tangential distortion, as
    %   modeled by undistortImage.
        K = intrinsics.K;
        fx = K(1, 1);
        fy = K(2, 2);
        skew = K(1, 2);
        cx = K(1, 3);
        cy = K(2, 3);

        % normalized image coordinates
        yn = (y - cy)/fy;
        xn = (x - cx - skew*yn)/fx;
        r2 = xn.^2 + yn.^2;

        k = intrinsics.RadialDistortion;
        radial = 1 + k(1)*r2 + k(2)*r2.^2;
        if numel(k) > 2
            radial = radial + k(3)*r2.^3;
        end
        p = intrinsics.TangentialDistortion;
        xnd = xn.*radial + 2*p(1)*xn.*yn + p(2)*(r2 + 2*xn.^2);
        ynd = yn.*radial + p(1)*(r2 + 2*yn.^2) + 2*p(2)*xn.*yn;

        xd = single(fx*xnd + skew*ynd + cx);
        yd = single(fy*ynd + cy);
    end

    function out = rescaleCoord(x, scale)
    % Map a coordinate between frames related by imresize.
        % scale about the image edge
        out = (x - 0.5)*scale + 0.5;
    end

    function out = shrinkArr(A, scale, varargin)
    % Shrink an array with imresize, dropping output pixels that lie outside it.
        out = imresize(A, scale, varargin{:});
        n = FtpSolver.shrunkArrSize(size(A, [1 2]), scale);
        out = out(1:n(1), 1:n(2), :);
    end

    function n = shrunkArrSize(sz, scale)
    % Rows and columns returned by shrinkArr for an array of size sz.
        n = max(1, floor(scale*sz + (1 - scale)/2 + 1e-9));
    end

    function delta = quadPeakOffset(fm, f0, fp)
    % Sub-bin offset of a spectral peak from its neighbors
    %   Fits a parabola through log-magnitudes at bins [-1, 0, +1] and
    %   returns the vertex position in [-0.5, 0.5]
        a = log(max(fm, realmin));
        b = log(max(f0, realmin));
        c = log(max(fp, realmin));
        denom = a - 2*b + c;
        if denom >= 0        % not a local max in log domain
            delta = 0;
        else
            delta = min(0.5, max(-0.5, 0.5*(a - c)/denom));
        end
    end

    function [minHeight, minProm] = peakThresholds(lineVals, peakMinFrac, peakPromFrac)
    % Fringe mean level and peak-to-trough amplitude from the intensity distribution.
        medianLevel = median(lineVals, 'omitmissing');
        amplitude = prctile(lineVals, 95) - prctile(lineVals, 5);
        minHeight = peakMinFrac  * medianLevel;
        minProm   = peakPromFrac * amplitude;
    end

    function [image, scaling] = readDavisFrame(addr, camInd, timestep)
    % Read one frame (or the set average) from a Davis file.
    %   Undoes the zero padding and area-of-interest offset that Davis
    %   applies, using the RealFrameSize/AOIused/CameraMaxNx attributes.
    %   Inputs:
    %       addr     - path to the .set or .im7 file
    %       camInd   - camera index in the buffer
    %       timestep - set index, 0/omitted for a single image, or
    %                   'avg' to average the whole set
    %   Outputs:
    %       image   - image array
    %       scaling - Davis scaling struct of the last frame read

        addr = convertStringsToChars(addr);

        if ~exist('timestep', 'var')
            timestep = 0;
        elseif strcmpi(timestep, 'avg')
            timestep = 1:lvsetsize(addr);
        end

        for i = 1:length(timestep)
            if timestep(i) ~= 0
                temp = readimx(addr, timestep(i));
            else
                temp = readimx(addr);
            end

            image = temp.Frames{camInd}.Components{1}.Planes{1}';

            % Crop image if Davis has padded it with zeros
            rfsIdx = [];
            % reposition image if AOI used
            aoiIdx = [];
            maxNxIdx = [];
            for k = 1:length(temp.Frames{camInd}.Attributes)
                if strcmpi(temp.Frames{camInd}.Attributes{k}.Name, 'RealFrameSize')
                    rfsIdx = k;
                end
                if strcmpi(temp.Frames{camInd}.Attributes{k}.Name, 'AOIused')
                    aoiIdx = k;
                end
                if strcmpi(temp.Frames{camInd}.Attributes{k}.Name, 'CameraMaxNx')
                    maxNxIdx = k;
                end
            end
            if ~isempty(rfsIdx)
                realFrameX = temp.Frames{camInd}.Attributes{rfsIdx}.Value(1);
                realFrameY = temp.Frames{camInd}.Attributes{rfsIdx}.Value(2);
                if ~isequal(size(image), [realFrameY, realFrameX])
                    image = image(1:realFrameY, 1:realFrameX);
                end
            end

            if ~isempty(aoiIdx)
                roiX = temp.Frames{camInd}.Attributes{aoiIdx}.Value(1) + 1;
                roiY = temp.Frames{camInd}.Attributes{aoiIdx}.Value(2) + 1;
                binX = temp.Frames{camInd}.Attributes{aoiIdx}.Value(3);
                binY = temp.Frames{camInd}.Attributes{aoiIdx}.Value(4);
                Nx = str2double(temp.Frames{camInd}.Attributes{maxNxIdx}.Value);
                Ny = str2double(temp.Frames{camInd}.Attributes{maxNxIdx + 1}.Value);

                if binX ~=  1 || binY ~= 1
                    if roiX ~= 1 || roiY ~= 1
                        error("readDavisFrame() cannot handle images " +  ...
                            "that have an area of interest and are also binned.")
                    end
                    imageFullSize = uint16(zeros(realFrameY, realFrameX));
                else
                    imageFullSize = uint16(zeros(Ny, Nx));
                end
                imageFullSize(roiY : roiY +  realFrameY - 1, roiX : roiX + realFrameX - 1) = image;
                image = imageFullSize;
            end

            if ~isscalar(timestep)
                if i == 1
                    imageSum = zeros(size(image));
                end
                imageSum = imageSum + double(image);
            end
        end

        if ~isscalar(timestep)
            image = imageSum / numel(timestep);
        end
        
        scaling = temp.Frames{camInd}.Scales;
        scaling.X.SlopeOrg = scaling.X.Slope;
        scaling.Y.SlopeOrg = scaling.Y.Slope;
    end

    function checkTimesteps(timesteps, nAvailable)
    % Raise an error unless timesteps are unique, ascending and available.
        if isempty(timesteps) || any(diff(timesteps) <= 0) || timesteps(end) > nAvailable
            error("Timesteps must be unique, in ascending order and between 1 and %d.", nAvailable)
        end
    end

    function s = timestepText(timesteps)
    % Timesteps as first:step:last, or just the first and last if irregular.
        step = unique(diff(timesteps));
        if isempty(timesteps)
            s = "none";
        elseif isscalar(timesteps)
            s = string(timesteps);
        elseif isscalar(step)
            s = sprintf("%d:%d:%d", timesteps(1), step, timesteps(end));
        else
            s = sprintf("%d to %d, irregularly spaced", timesteps(1), timesteps(end));
        end
    end

    function stats = addToStats(stats, frames)
    % Add a block of frames to the running statistics of a field, ignoring NaN.
    %   The statistics of each frame are merged into stats with the formula
    %   of Chan, Golub and LeVeque.
        for k = 1:size(frames, 3)
            vals = double(reshape(frames(:, :, k), [], 1));
            invalid = isnan(vals);
            count = numel(vals) - nnz(invalid);
            if count == 0
                continue
            end

            frameMean = sum(vals, "omitnan")/count;
            vals = vals - frameMean;
            vals(invalid) = 0;

            total = stats.count + count;
            delta = frameMean - stats.mean;
            stats.sumSqDev = stats.sumSqDev + vals'*vals + delta^2*stats.count*count/total;
            stats.mean = stats.mean + delta*count/total;
            stats.count = total;
        end
    end

    function p = absolutePath(p)
    % Full path of an existing file, resolving relative paths and "..".
        info = dir(p);
        if numel(info) ~= 1 || info.isdir
            error("File not found: %s", p)
        end
        p = string(fullfile(info.folder, info.name));
    end

    function s = logValue(v)
    % Format one setting for the log file. Large arrays are summarized.
        if isempty(v)
            s = "none";
        elseif isstring(v) || ischar(v)
            s = strjoin(string(v), ", ");
        elseif islogical(v) && isscalar(v)
            if v
                s = "yes";
            else
                s = "no";
            end
        elseif isnumeric(v) || islogical(v)
            if numel(v) > 100
                s = "array of size " + mat2str(size(v));
            else
                if isvector(v)
                    v = reshape(v, 1, []);
                end
                s = string(mat2str(double(v), 6));
            end
        else
            s = "(" + class(v) + ")";
        end
    end
  
    function surfaceCoeffs = fitCoeffSurfaces(coeffMatOrg)
    % Fit a second-order surface to each pixelwise coefficient plane.
    %   Each plane is fitted by least squares over its finite
    %   (calibrated) pixels with 
    %       c = p00 + p10*x + p01*y + p20*x^2 + p11*x*y + p02*y^2, 
    %   where x and y are the RAW pixel column and row indices. 
    %   Input:
    %       coeffMatOrg   - pixelwise coefficients, RAW frame, NaN outside
    %                       the calibrated region
    %   Output:
    %       surfaceCoeffs - 6 x nPlanes; column i holds
    %                       [p00; p10; p01; p20; p11; p02] of plane i
        [Ny, Nx, nPlanes] = size(coeffMatOrg);
        [xMesh, yMesh] = meshgrid(1:Nx, 1:Ny);
        surfaceCoeffs = zeros(6, nPlanes);
        for i = 1:nPlanes
            c = coeffMatOrg(:,:,i);
            valid = isfinite(c);
            A = FtpSolver.quadBasis(xMesh(valid), yMesh(valid));
            % scale each column to unit length
            colNorms = vecnorm(A);
            surfaceCoeffs(:, i) = ((A ./ colNorms) \ c(valid)) ./ colNorms';
        end
    end

    function coeffPlanes = evalCoeffSurfaces(surfaceCoeffs, xMesh, yMesh)
    % Evaluate the fitted coefficient surfaces at RAW pixel coordinates.
    %   Inputs:
    %       surfaceCoeffs - 6 x nPlanes, from fitCoeffSurfaces
    %       xMesh, yMesh  - RAW pixel column and row indices
    %   Output: 
    %       coeffPlanes   - size(xMesh) x nPlanes
        coeffPlanes = reshape(FtpSolver.quadBasis(xMesh(:), yMesh(:)) * surfaceCoeffs, ...
                              [size(xMesh), size(surfaceCoeffs, 2)]);
    end

    function A = quadBasis(x, y)
    % Terms of the second-order surface, one column each: 1, x, y, x^2, x*y, y^2.
        A = [ones(size(x)), x, y, x.^2, x.*y, y.^2];
    end

    function [L, d] = fitTakedaModel(phaseVec, heightVec, weights, f0, boundsL, boundsD, dScale)

    % Bounded weighted least-squares fit of h = L*dPhi./(dPhi - 2*pi*f0*d).
    %   Minimizes sum((weights.*(h - model)).^2). L enters the model
    %   linearly, so for a fixed d the best L follows in closed form and is
    %   clipped to boundsL. d is found by a bounded one-dimensional search
    %   over theta, with d = dScale*tan(theta), which maps an infinite bound
    %   on d to a finite bound on theta.
        phaseVec  = phaseVec(:);
        heightVec = heightVec(:);
        w2        = weights(:).^2;

        shape  = @(dd) phaseVec ./ (phaseVec - 2*pi*f0*dd);
        bestL  = @(g) min(max(sum(w2.*heightVec.*g) / sum(w2.*g.^2), ...
            boundsL(1)), boundsL(2));
        misfit = @(g) sum(w2.*(heightVec - bestL(g)*g).^2);
        cost   = @(theta) misfit(shape(dScale*tan(theta)));

        thetaBounds = atan(boundsD / dScale);
        theta = fminbnd(cost, thetaBounds(1), thetaBounds(2), ...
            optimset('TolX', 1e-12));
        d = dScale*tan(theta);
        L = bestL(shape(d));
    end

    function drawFaultFrame(fig, step)
        % Move a testFaultDetection figure step timesteps and redraw it.
        %   The figure's UserData holds the frames, the index of the frame
        %   shown and the graphics handles.
        state = fig.UserData;
        index = min(max(state.index + step, 1), numel(state.frames));
        if index == state.index
            return
        end
        frame = state.frames{index};
        ax = state.axesHandles;
        im = state.images;

        im(1).CData = frame.image;
        clim(ax(1), prctile(frame.image, [1 99], 'all'));

        delete(state.overlays);
        state.overlays = gobjects(0);
        if frame.discarded
            blank = nan(size(frame.image));
            im(2).CData = blank;
            im(3).CData = blank;
            im(4).CData = zeros(size(frame.image));
        else
            im(2).CData = frame.wrapped;
            im(3).CData = frame.phase;
            im(4).CData = double(frame.faults);

            % a residue sits at the centre of its 2x2 square
            [rowP, colP] = find(frame.charge > 0);
            [rowN, colN] = find(frame.charge < 0);
            state.overlays(end + 1) = line(ax(2), 'XData', colP + 0.5, 'YData', rowP + 0.5, ...
                'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 6, ...
                'Color', [0.85 0.2 0.15], 'LineWidth', 1.5);
            state.overlays(end + 1) = line(ax(2), 'XData', colN + 0.5, 'YData', rowN + 0.5, ...
                'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 6, ...
                'Color', [0.1 0.45 0.85], 'LineWidth', 1.5);

            for k = 1:size(frame.boxes, 1)
                b = frame.boxes(k, :);
                position = [b(3) - 0.5, b(1) - 0.5, b(4) - b(3) + 1, b(2) - b(1) + 1];
                state.overlays(end + 1) = rectangle(ax(2), 'Position', position, ...
                    'EdgeColor', [1 0.75 0], 'LineWidth', 1.5);
                state.overlays(end + 1) = rectangle(ax(4), 'Position', position, ...
                    'EdgeColor', [0.6 0.8 1], 'LineWidth', 1.5);
            end
            for k = 1:size(frame.flagRects, 1)
                state.overlays(end + 1) = rectangle(ax(3), 'Position', frame.flagRects(k, :), ...
                    'EdgeColor', 'r', 'LineWidth', 1.5);
            end
        end

        state.layout.Title.String = frame.summary + ...
            ". Left and right arrow keys change the timestep.";
        state.index = index;
        fig.UserData = state;
    end

    function q = unwrapAlong(p, dim)
    % Reimplementation of unwrap() for speed.
        if ~allfinite(p)
            q = unwrap(p, [], dim);
            return
        end

        jump = diff(p, 1, dim);
        isJump = find(abs(jump) >= pi);
        turns = jump(isJump) ./ (2*pi);
        roundDown = abs(rem(turns, 1)) <= 0.5;
        turns(roundDown) = fix(turns(roundDown));
        turns = round(turns);

        % index in p of the second sample of each jump
        n = size(p, 1);
        if dim == 1
            pIdx = isJump + ceil(isJump ./ (n - 1));
        else
            pIdx = isJump + n;
        end

        nTurns = zeros(size(p), 'like', p);
        nTurns(pIdx) = turns;
        q = p - (2*pi)*cumsum(nTurns, dim);
    end

    function [filters, padSize] = morletFilters(imgSize, scales, anglesDeg, sigma, gamma)
    % Fourier-domain Morlet filters, one per scale and angle.
    %   Built for an image of size imgSize after morletCWT has padded it by
    %   padSize on every side.
    %   2-D: the wavenumbers (kx, ky), in radians per pixel, are rotated by
    %   each angle theta and stretched by each scale a,
    %       u = a*(kx*cos(theta) - ky*sin(theta))
    %       v = a*(kx*sin(theta) + ky*cos(theta))
    %   and the filter is exp(-sigma^2*((u - omega0)^2 + (gamma*v)^2)/2),
    %   omega0 = 6, scaled to a peak gain of one (the L1 normalization of
    %   cwtft2).
    %   1-D: the analytic Morlet exp(-sigma^2*(a*k - omega0)^2/2), with one
    %   filter per scale. 
    %   Output: [rows cols nScales nAngles] in 2-D, [1 N nScales] in 1-D.
        omega0 = 6;
        padSize = ceil(3*sigma*max(scales));

        if min(imgSize) == 1
            N = max(imgSize) + 2*padSize;
            k = (2*pi/N) * [0:floor(N/2), -ceil(N/2)+1:-1];
            filters = zeros(1, N, numel(scales));
            for iS = 1:numel(scales)
                filters(1, :, iS) = exp(-sigma^2 * (scales(iS)*k - omega0).^2 / 2);
            end
        else
            nRows = imgSize(1) + 2*padSize;
            nCols = imgSize(2) + 2*padSize;
            kx = 2*pi/nCols * [0:floor((nCols-1)/2), floor((nCols-1)/2)-nCols+1:-1];
            ky = 2*pi/nRows * [0:floor((nRows-1)/2), floor((nRows-1)/2)-nRows+1:-1];
            [KX, KY] = meshgrid(kx, ky);
            anglesRad = deg2rad(anglesDeg);
            filters = zeros(nRows, nCols, numel(scales), numel(anglesRad));
            for iA = 1:numel(anglesRad)
                cosA = cos(anglesRad(iA));
                sinA = sin(anglesRad(iA));
                for iS = 1:numel(scales)
                    a = scales(iS);
                    u = a*(cosA*KX - sinA*KY);
                    v = a*(sinA*KX + cosA*KY);
                    mask = exp(-sigma^2 * ((u - omega0).^2 + (gamma*v).^2)/2);
                    filters(:, :, iS, iA) = mask/max(mask, [], 'all');
                end
            end
        end
        filters(filters < 1e-12) = 0;
        filters = single(filters);
    end

    function W4D = morletCWT(img, filters, padSize, fringeNormalAxis)
    % Continuous Morlet wavelet transform of a 1-D or 2-D input.
    %   Returns the complex CWT coefficients of IMG as an array of size
    %   [size(IMG,1), size(IMG,2), nScales, nAngles], L1-normalized.
    %   filters and padSize come from morletFilters, built for an image of
    %   the size of IMG: the image is padded by padSize on every side, and
    %   its spectrum is multiplied by each filter and transformed back.
    %
    %   2-D input: one filter per scale and angle. With fringeNormalAxis
    %   'X' or 'Y', the padding is zeros across the fringes (along that
    %   axis) and mirrored along them; otherwise zeros on all sides.
    %
    %   1-D input (row or column vector): one filter per scale, nAngles = 1,
    %   zero padding at both ends.
        if ~exist('fringeNormalAxis', 'var')
            fringeNormalAxis = '';
        end

        if min(size(img)) == 1
            isCol = iscolumn(img);
            sig = padarray(img(:).', [0 padSize], 0);      % work on a padded row
            fSig = fft(sig);
            W4D = ifft(fSig .* filters, [], 2);     % one row per scale
            W4D = W4D(1, padSize+1:end-padSize, :);
            if isCol
                W4D = permute(W4D, [2 1 3 4]);
            end
        else
            if strcmpi(fringeNormalAxis, 'X')
                paddedImg = padarray(img, [0 padSize], 0);
                paddedImg = padarray(paddedImg, [padSize 0], 'symmetric');
            elseif strcmpi(fringeNormalAxis, 'Y')
                paddedImg = padarray(img, [padSize 0], 0);
                paddedImg = padarray(paddedImg, [0 padSize], 'symmetric');
            else
                paddedImg = padarray(img, [padSize padSize], 0);
            end
            F = fft2(paddedImg);
            W4D = zeros(size(filters, 1:4), 'like', F);
            for iA = 1:size(filters, 4)
                for iS = 1:size(filters, 3)
                    W4D(:, :, iS, iA) = ifft2(F .* filters(:, :, iS, iA));
                end
            end
            W4D = W4D(padSize+1:end-padSize, padSize+1:end-padSize, :, :);
        end
    end
end

%% ----------- Standalone functions -----------
methods (Static)
    function img = subtractDC(img, period)
    % Remove the slowly varying component of an image.
        N = 2*floor(2*period) + 1;
        dc = imgaussfilt(img, sqrt((N^2-1)/6), 'Padding', 'symmetric');
        img = img - dc;
    end

    function data = subtractPlane(data, downscaleFactor)
    % Fit and subtract a plane from each timestep slice of data array.
    % Downscales data array in spatial dimensions by downscaleFactor.

        if ~exist('downscaleFactor', 'var')
            downscaleFactor = 0.2;
        end
        [Ny, Nx, Nt] = size(data);
        [xGrid, yGrid] = meshgrid(1:Nx, 1:Ny);
        xGrid_coarse = imresize(xGrid, downscaleFactor, 'bilinear', Antialiasing=false);
        yGrid_coarse = imresize(yGrid, downscaleFactor, 'bilinear', Antialiasing=false);

        for i = 1:Nt
            % fit plane to data and subtract
            temp = double(imresize(data(:,:,i), downscaleFactor, ...
                          'bilinear', Antialiasing=false));
            valid = isfinite(temp);
            if nnz(valid) < 3
                continue
            end
            A = [ones(nnz(valid), 1), xGrid_coarse(valid), yGrid_coarse(valid)];
            p = A \ temp(valid);
            fittedPlane = p(1) + p(2)*xGrid + p(3)*yGrid;
            data(:,:,i) = data(:,:,i) - fittedPlane;
        end
    end

    function [period, normalAxis, tiltAngle, normalVec] = analyzeFringe(img)
    % Estimate fringe period and orientation via FFT
    %
    %   Applies a Hann window to the image and locates the dominant
    %   spectral peak outside the low-frequency core.
    %
    %   period      - fringe period in pixels
    %   normalAxis  - 'X' if the pattern normal is closer to the x axis,
    %                 'Y' otherwise
    %   tiltAngle   - angle in degrees, in [-45, 45], from the positive
    %                 normalAxis to the pattern normal, positive towards
    %                 the other positive axis. 0 when the fringes are
    %                 aligned with the image axes.
    %   normalVec   - fringe normal unit vector [vx, vy]
    %
        img = double(img);
        [ny, nx] = size(img);

        img = FtpSolver.subtractDC(img, max(ny,nx)/8);

        % suppress spectral leakage
        hannWin = @(n) 0.5*(1 - cos(2*pi*(0:n-1)'/(n-1)));
        win = hannWin(ny) * hannWin(nx)';
        F = abs(fft2(img .* win));

        % integer frequency grids
        px = [0:floor(nx/2), -ceil(nx/2)+1:-1];
        py = [0:floor(ny/2), -ceil(ny/2)+1:-1];
        [PX, PY] = meshgrid(px, py);

        % search one half-plane and exclude the low-frequency core
        % the carrier must complete at least minCycles fringes
        minCycles = 5;
        mask = (PX > 0 | (PX == 0 & PY > 0)) & (PX.^2 + PY.^2 >= minCycles^2);

        Fm = F;
        Fm(~mask) = 0;
        [peakVal, ind] = max(Fm(:));
        if peakVal == 0
            error("analyzeFringe: no spectral peak found.")
        end
        [iPk, jPk] = ind2sub(size(Fm), ind);

        % quality check
        if peakVal < 10*median(F(mask))
            warning("analyzeFringe: dominant spectral peak is weak " + ...
                "(SNR ~%.3g). The detected period may be unreliable; " + ...
                "verify against the image.", peakVal/median(F(mask)))
        end

        % sub-bin refinement: quadratic interpolation of the log-magnitude
        % through the peak and its two neighbors, per frequency direction
        dx = FtpSolver.quadPeakOffset( ...
            F(iPk, mod(jPk - 2, nx) + 1), peakVal, F(iPk, mod(jPk, nx) + 1));
        dy = FtpSolver.quadPeakOffset( ...
            F(mod(iPk - 2, ny) + 1, jPk), peakVal, F(mod(iPk, ny) + 1, jPk));

        fx = (px(jPk) + dx)/nx;      % cycles per pixel
        fy = (py(iPk) + dy)/ny;

        period = 1/hypot(fx, fy);

        if abs(fx) >= abs(fy)
            normalAxis = 'X';       % fx > 0 by construction of the half-plane
            tiltAngle = atand(fy/fx);
        else
            normalAxis = 'Y';
            if fy < 0                % report the conjugate with fy > 0
                fx = -fx;
                fy = -fy;
            end
            tiltAngle = atand(fx/fy);
        end
        normalVec = [fx, fy]/norm([fx, fy]);
    end

    function elev = evalPolyElev(phase, coeffs)
    % Evaluate the polynomial phase-to-height model.
    % h = sum_i coeffs(:,:,i) .* phase.^(i-1)
    % coeffs planes are broadcast over the time dimension of phase.
        elev = zeros(size(phase), 'like', phase);
        for i = 1:size(coeffs, 3)
            elev = elev + phase.^(i - 1) .* coeffs(:,:,i);
        end
    end

    function elev = evalTakedaElev(phaseDiff, L, d, f0)
    % Evaluate the Takeda phase-to-height model.
        elev = L*phaseDiff ./ (phaseDiff - 2*pi*f0*d);
    end

    function makeVideo(filename, framerate)
    % Read all images in directory and convert into animation.
        addr = uigetdir();
        if addr == 0
            return
        end

        filenames = dir(fullfile(addr, "*.png"));

        videoFilename = fullfile(addr, (filename + ".mp4"));
        videoSuffix = 2;
        while isfile(videoFilename)
            videoFilename = sprintf('%s_%g.mp4', fullfile(addr, filename), videoSuffix);
            videoSuffix = videoSuffix + 1;
        end

        v = VideoWriter(videoFilename,  'MPEG-4');
        v.FrameRate = framerate;
        open(v)

        for i = 1:length(filenames)
            frame = imread(fullfile(filenames(i).folder, filenames(i).name));
            if size(frame, 2) > 1920
                frame = imresize(frame, 1920/size(frame,2));
            end

            writeVideo(v, frame)
        end
        close(v)
    end

    function img = readTiffFrame(file)
    % Read the first image of a TIFF file.
    %   An uncompressed 8- or 16-bit greyscale file whose strips are stored
    %   back to back is read with a single fread, several times faster than
    %   imread. Every other TIFF is read with the Tiff object.
        info = imfinfo(file);
        info = info(1);
        nBytes = info.Width * info.Height * info.BitsPerSample(1) / 8;
        isPlain = strcmp(info.Compression, "Uncompressed") ...
            && isscalar(info.BitsPerSample) && ismember(info.BitsPerSample, [8 16]) ...
            && (~isfield(info, "SampleFormat") || strcmp(info.SampleFormat, "Unsigned integer")) ...
            && strcmp(info.ByteOrder, "little-endian") ...
            && strcmp(info.PhotometricInterpretation, "BlackIsZero") ...
            && ~isempty(info.StripOffsets) ...
            && all(diff(double(info.StripOffsets(:))) == double(info.StripByteCounts(1:end-1)')) ...
            && sum(info.StripByteCounts) == nBytes;

        if isPlain
            fid = fopen(file, "r", "l");
            if fid < 0
                error("Cannot open %s.", file);
            end
            closeFile = onCleanup(@() fclose(fid));
            fseek(fid, info.StripOffsets(1), "bof");
            % TIFF stores the image row by row, MATLAB column by column
            img = fread(fid, [info.Width, info.Height], "*uint" + info.BitsPerSample)';
            if numel(img) ~= info.Width * info.Height
                error("%s ends before the end of its image data.", file);
            end
        else
            % libtiff warns about private tags that many cameras write
            warnState = warning("off", "imageio:tiffmexutils:libtiffWarning");
            restoreWarn = onCleanup(@() warning(warnState));
            t = Tiff(file, "r");
            closeTiff = onCleanup(@() t.close());
            img = t.read();
        end
    end
end

end