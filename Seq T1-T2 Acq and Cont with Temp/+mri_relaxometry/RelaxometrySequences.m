% This code is responsible for the main T1 and T2 acquisitions
% It translates the cfg settings into Pure Devices structures (Seq, AQ, TX, and Grad)
% and runs the actual 2D and 0D pulse sequences on the MagSpec MRI
% Both 2D T1 and 2D T2 use the exact same slice setup (configure2DSlice) so their
% 2D maps always line up pixel-for-pixel at the same spot in the test tube
% Parts of the sequence setup are adapted from MagSpec demo files
% (Example_Spin_Echo_T1.m, Example_Spin_Echo_T2.m, Demo_T1.m, Demo_T2.m)

classdef RelaxometrySequences

    methods (Static)
        %Deciding if the Acquisiton mode is 2d_fast or 0d_fast, so the correct call can be matched
        %Allowing rest of the program to call for measureT1 and measureT2 without caring what mode is active

        function res = measureT1(hw, cfg)
            switch lower(strtrim(cfg.AcquisitionMode))
                case '2d_fast'
                    res = mri_relaxometry.RelaxometrySequences.measureT1_2D(hw, cfg);
                case '0d_fast'
                    res = mri_relaxometry.RelaxometrySequences.measureT1_0D_Fast(hw, cfg);
                otherwise
                    error('Unsupported AcquisitionMode "%s".', cfg.AcquisitionMode);
            end
        end
        function res = measureT2(hw, cfg)
            switch lower(strtrim(cfg.AcquisitionMode))
                case '2d_fast'
                    res = mri_relaxometry.RelaxometrySequences.measureT2_2D(hw, cfg);
                case '0d_fast'
                    res = mri_relaxometry.RelaxometrySequences.measureT2_0D_Fast(hw, cfg);
                otherwise
                    error('Unsupported AcquisitionMode "%s".', cfg.AcquisitionMode);
            end
        end

        function res = measureT1_2D(hw, cfg)

            %Creating a blank Seq, TX, AQ, Grad structs and run MagSpec ReestStructs
            %Code uses MagSpec Code - StandardFunctions/pdFunctions/ResetStructs.m
            %ResetStructs make sure that no settings from a previous T2 scan leak into curren T1 scan
            HW = hw.HW;
            Seq = struct(); TX = struct(); AQ = struct(); Grad = struct();
            ResetStructs;

            %Adapted from Example_Spin_Echo_T1.m
            Seq.Recovery    = mri_relaxometry.RelaxometrySequences.resolveRecoveryMode(cfg);
            Seq.T1Estimated = cfg.T1Estimated_s;
            Seq.T2Estimated = cfg.T2Estimated_s;

            %'Inversion' (180° flip, 2× signal range, best for short-T1 nanoparticles) 
            %Or 'Saturation' (90° flip, resets magnetization to 0 every shot so LoopsBreak 
            %stays short 0.8 s even for long-T1 water acquisiton)
            if strcmpi(Seq.Recovery, 'Inversion')
                Seq.LoopsBreak = max(cfg.T1Estimated_s * 2.5, 0.8);
                minFlipStart_s = 6e-3;
            else
                Seq.LoopsBreak = 0.8;
                minFlipStart_s = 12e-3; % prepare_Recovery needs >= 12 ms for saturation spoiler + tGradEC
            end

            %Recovery Delay Schedule
            %Adapted from Echo_Spin_Echo_T1.m and uses prepare_Recovery.m

            %Signal sequence_Spin_Echo to insert a 180/90 deg prepareation pulse
            %Before each imaging block using prepare_Recovery
            Seq.Function_Prepare_Measurement = @prepare_Recovery;

            %nFlip spaces the recovery delay logarithmically (tFlipLog) from:
            %T1/5 to 4 x T1, allowing both the early recovery and the flat equilibrium taile to be captured
            Seq.tFlipStart = max(minFlipStart_s, cfg.T1Estimated_s / 5);
            Seq.tFlipEnd   = cfg.T1Estimated_s * 4;
            Seq.tFlipLog   = 1;
            %1 dummy preloop before real data loops, so spins start in a consistent steady state.
            Seq.nPreLoops  = 1;
            Seq.nFlips     = max(4, cfg.NT1Points2D);
            Seq.Loops      = Seq.nPreLoops + Seq.nFlips;

            %Adapts LoopSaveAllData, Find_Frequency_Interval, tEcho from Magspec Example_Spin_Echo_T1.m
            %Forced Magspec to keep every Recovery Image is SeqLoop.dataLoop() - important when active plotting is disabled
            Seq.LoopSaveAllData         = 1;
            %Disables sweeps during middle of sequence, as the runner handle frequency drift between each cycle
            Seq.Find_Frequency_interval = Inf;
            Seq.tEcho                   = cfg.TEcho2D_s;

            %Turns off all PureDevices PopUps during the loop, to prevent any laggings and crashes
            Seq = mri_relaxometry.RelaxometrySequences.disableSpinEchoPlots(Seq);
            Seq.plot_iLaplaceMean = 0;
            Seq.plot_iLaplace3D   = 0;

            %SpoilFactor, MaxGradAmpSlice adapted from MagSpec
            %Configuring 2D Slice geometry and RF pulse shape
            Seq.AQSlice = mri_relaxometry.RelaxometrySequences.configure2DSlice(cfg);
            Seq.AQSlice(1).excitationPulse = @Pulse_RaisedCos;
            Seq.AQSlice(1).inversionPulse  = @Pulse_Rect_Composite180;
            %Spoiler
            Seq.AQSlice(1).SpoilFactor     = [10, 1, 1];

            %Total number of phase-encoding lines
            totalKLines = Seq.AQSlice(1).nPhase(2) * Seq.AQSlice(1).PhaseOS(2);
            %Caps echo train length at 1.5 x T2 so short-T2 nanoparticles don't decay before k-space finishes
            maxEchoes   = max(1, floor(1.5 * cfg.T2Estimated_s / Seq.tEcho));
           
            %Instead of acquring 1 line per shot, we can use TurboFactor
            %TurboFactor acquires multiple lines per scho train
            %It is capped at 2.5 x T2 /Echo so short-T2 magnetic Nanoparticles dont decay before k-space finishes
            Seq.AQSlice(1).TurboFactor = mri_relaxometry.RelaxationAnalyzer.largestDivisorAtMost( ...
                totalKLines, min(totalKLines, maxEchoes));
            Seq.AQSlice(1).TurboBreak  = Seq.LoopsBreak;
            Seq.tRep                   = Seq.LoopsBreak;
            Seq.MaxGradAmpSlice        = 0.05;

            %sequence_Spin_Echo, cat(), bsxfun(@times, ) are adapted from MagSpec
            %sequence_Spin_Echo fins the actual 2D spin-echo pulse program on Magspec
            [SeqLoop, hw.MySave] = sequence_Spin_Echo(HW, Seq, AQ, TX, Grad, hw.MySave);

            %Skips DummyLoop, and stacks 5 real recovery images along dimension 5 (ImageZAll)
            idxFlips  = SeqLoop.nPreLoops + (1:SeqLoop.nFlips);
            ImageZAll = cat(5, SeqLoop.dataLoop(idxFlips).ImageZ);

            %Pictures are phase corrected, using the last fully recovered image's phase
            %Negative inversion signal stays negative on the real axis
            ImageZAll = bsxfun(@times, ImageZAll, exp(-1i * angle(ImageZAll(:, :, :, :, end))));
            dataTime = reshape(SeqLoop.tFlip(idxFlips), 1, []);
            %Uses Brightest last image (refMag) to find the 5.0 mm tube (buildCapillarySageROI)
            refMag   = squeeze(abs(ImageZAll(:, :, :, :, end)));
            roiMask  = mri_relaxometry.RelaxationAnalyzer.buildCapillarySafeROI(refMag, cfg.RoiRelThreshold);
             %Reshape stack to (rows x cols x nFlips) and call fit2DRelaxation Map
            imgStack = reshape(real(ImageZAll), size(refMag, 1), size(refMag, 2), SeqLoop.nFlips);
            res = mri_relaxometry.RelaxationAnalyzer.fit2DRelaxationMap( ...
                imgStack, dataTime, roiMask, true, cfg.T1Estimated_s);
        end

        %Follows a similar structure to function res = measureT1_2D(hw, cfg)
        function res = measureT2_2D(hw, cfg)

            %Creating blank Seq, TX, AQ, Grad structs and running MagSpec ResetStructs
            %Code uses MagSpec Code - StandardFunctions/pdFunctions/ResetStructs.m
            %ResetStructs makes sure no leftover T1 settings leak into this T2 scan
            HW = hw.HW;
            Seq = struct(); TX = struct(); AQ = struct(); Grad = struct();
            ResetStructs;

            %Adapted from MagSpec Example_Spin_Echo_T2.m
            %Sets total echo train time (5 x T2, at least 12 echoes so we have enough points to fit)
            Seq.T2Estimated = cfg.T2Estimated_s;
            Seq.T1Estimated = cfg.T1Estimated_s;
            Seq.tEcho       = cfg.TEcho2D_s;
            Seq.tEchoTrain  = max(cfg.T2Estimated_s * 5, Seq.tEcho * 12);
            Seq.LoopsBreak  = max(cfg.T1Estimated_s * 2.5, 0.8);
            Seq.Loops       = 1;

            %Forces MagSpec to save the image data in SeqLoop.dataLoop (needed when live plotting is off)
            Seq.LoopSaveAllData         = 1;
            %Disables sweeps during the sequence since the runner checks frequency drift between cycles
            Seq.Find_Frequency_interval = Inf;

            %Turns off all Pure Devices popups during the loop to prevent lagging and crashes
            Seq = mri_relaxometry.RelaxometrySequences.disableSpinEchoPlots(Seq);
            Seq.plot3D = 0;

            %Uses the exact same 2D slice setup as T1 so the T1 and T2 maps line up pixel-for-pixel
            %Pulse shapes and thicknessInversion adapted from Example_Turbo_Spin_Echo_T2_singleShot_for_Water.m
            Seq.AQSlice = mri_relaxometry.RelaxometrySequences.configure2DSlice(cfg);
            %Makes the 180 refocusing slice 1.5x thicker so we don't lose signal at the slice edges
            Seq.AQSlice(1).thicknessInversion = cfg.SliceThickness_m * 1.5;
            Seq.AQSlice(1).excitationPulse    = @Pulse_Sinc_3_Hamming;
            Seq.AQSlice(1).inversionPulse     = @Pulse_Rect;
            %Spoiler adapted from Example_Spin_Echo_T2.m
            Seq.AQSlice(1).SpoilFactor        = [4, 0, 0];

            %Total number of phase-encoding lines
            totalKLines = Seq.AQSlice(1).nPhase(2) * Seq.AQSlice(1).PhaseOS(2);
            %For long T2 (like water) split odd and even echoes for a fast single-shot scan
            %For short T2 (like nanoparticles) pack echoes closer together and use phase cycling to remove extra echoes
            if cfg.T2Estimated_s >= 0.25
                Seq.AQSlice(1).oddEvenEchoes = 1;
                Seq.AQSlice(1).phaseCycling  = 0;
            else
                Seq.AQSlice(1).oddEvenEchoes = 0;
                Seq.AQSlice(1).phaseCycling  = 1;
            end

            %Picks the largest TurboFactor that still gives at least 6 echo images along the decay curve
            %nImages formula adapted from Example_Turbo_Spin_Echo_T2_singleShot_for_Water.m
            minTargetEchoImages = 6;
            maxTurbo = max(1, floor(Seq.tEchoTrain / ...
                (minTargetEchoImages * Seq.tEcho * (Seq.AQSlice(1).oddEvenEchoes + 1))));
            Seq.AQSlice(1).TurboFactor = mri_relaxometry.RelaxationAnalyzer.largestDivisorAtMost( ... 
                totalKLines, min(totalKLines, maxTurbo));
            Seq.AQSlice(1).nImages = max(4, round(Seq.tEchoTrain / ...
                (Seq.tEcho * Seq.AQSlice(1).TurboFactor * (Seq.AQSlice(1).oddEvenEchoes + 1))));
            Seq.AQSlice(1).TurboBreak = Seq.LoopsBreak;
            Seq.tRep                  = Seq.LoopsBreak;

            Seq.MaxGradAmpSlice         = 0.05;
            Seq.SteadyState_PreShots90  = 0;
            Seq.SteadyState_PreShots180 = 0;

            %Runs the 2D multi-echo spin-echo pulse program on MagSpec (from Example_Spin_Echo_T2.m)
            [SeqLoop, hw.MySave] = sequence_Spin_Echo(HW, Seq, AQ, TX, Grad, hw.MySave);

            %Reads the images from dataLoop(end) since turning LoopPlot = 0 skips copying ImageZ into SeqLoop.data
            if isfield(SeqLoop, 'dataLoop') && ~isempty(SeqLoop.dataLoop) && isfield(SeqLoop.dataLoop(end), 'ImageZ')
                dOut = SeqLoop.dataLoop(end);
            else
                dOut = SeqLoop.data;
            end

            %Phase-corrects all echo images using the first echo (brightest image for T2 decay)
            %Adapted from MagSpec Example_Spin_Echo_T2.m
            ImageZ   = bsxfun(@times, dOut.ImageZ, exp(-1i * angle(dOut.ImageZ(:, :, :, :, 1))));
            nImg     = size(ImageZ, 5);
            dataTime = mean(dOut.tImageZ(1:nImg, :), 2).';
            %Uses the brightest first echo image (refMag) to find the 5.0 mm tube (buildCapillarySafeROI)
            refMag   = squeeze(abs(ImageZ(:, :, :, :, 1)));
            roiMask  = mri_relaxometry.RelaxationAnalyzer.buildCapillarySafeROI(refMag, cfg.RoiRelThreshold);
            %Reshapes stack to (rows x cols x nImg)
            imgStack = reshape(real(ImageZ), size(refMag, 1), size(refMag, 2), nImg);

            %Cuts off late pure-noise echoes past 6 x T2 so flat noise doesn't throw off the T2 fit
            if numel(dataTime) > 4
                dt = max(eps, mean(diff(dataTime)));
                nKeep = min(numel(dataTime), max(4, ceil(6 * cfg.T2Estimated_s / dt)));
                dataTime = dataTime(1:nKeep);
                imgStack = imgStack(:, :, 1:nKeep);
            end

            %Calls fit2DRelaxationMap with isT1 = false (T2 decay fit with no end offset)
            res = mri_relaxometry.RelaxationAnalyzer.fit2DRelaxationMap( ...
                imgStack, dataTime, roiMask, false, cfg.T2Estimated_s);
        end
        
        %Fast bulk 0D T1 measurement (whole sample, no 2D imaging)
        %Adapted from MagSpec Demo_T1.m (calls StandardFunctions/pdSequences/sequence_Recovery.m)
        function res = measureT1_0D_Fast(hw, cfg)
            HW = hw.HW;
            Seq = struct(); TX = struct(); AQ = struct(); Grad = struct(); %#ok<NASGU>
            ResetStructs;

            Seq.T1Estimated         = cfg.T1Estimated_s;
            Seq.T1EstimatedMin      = cfg.T1Estimated_s / 4;
            Seq.T1EstimatedMax      = cfg.T1Estimated_s * 2;
            %tRelax = 0 runs single-shot Inversion Snapshot (one 180 flip followed by small 3 deg pulses)
            Seq.tRelax              = 0;
            Seq.excitationFlipAngle = 3;

            %Build a log-spaced tFlip list where every gap (TR) is at least 12 ms
            %Prevents MagSpec's "AQ window too close to CL time" error in TR #2 for short-T1 nanoparticles
            minStep_s  = 12e-3;
            tFlipStart = max(minStep_s, cfg.T1Estimated_s / 10);
            tFlipEnd   = max(tFlipStart + 8 * minStep_s, cfg.T1Estimated_s * 5);
            tRaw       = logspace(log10(tFlipStart), log10(tFlipEnd), 30);
            tSafe      = tRaw(1);
            for k = 2:numel(tRaw)
                if (tRaw(k) - tSafe(end)) >= minStep_s
                    tSafe(end + 1) = tRaw(k); %#ok<AGROW>
                end
            end
            Seq.tFlip               = tSafe;
            Seq.nFids               = numel(tSafe);
            Seq.tFlipStart          = tSafe(1);
            Seq.tFlipEnd            = tSafe(end);

            Seq.recovery            = 'Inversion';
            Seq.ConsoleOut          = 0;
            Seq.average             = 1;
            Seq.tAQFID              = 200e-6;
            Seq.tFlipLog            = 1;
            Seq.Spoil.UseCoordinate = 1;

            %Must be logical false (not 0) or MagSpec's sequence_Recovery.m turns plotting back on
            Seq.plot      = false;
            Seq.plotTR    = false;
            Seq.plotSeq   = false;
            Seq.plotSeqTR = false;

            %Turns off fit_exp popup (hParent = 0) and sets T1 recovery fit options
            Seq.fitExp.hParent                = 0;
            Seq.fitExp.EndOffset              = 1;
            Seq.fitExp.RingFilter             = 0;
            Seq.fitExp.DoubleExp              = 0;
            Seq.fitExp.CorrectFrequencyOffset = 1;
            Seq.fitExp.CorrectFrequencyDrift  = 0;

            %Runs MagSpec's sequence_Recovery which acquires the FIDs and fits T1 automatically
            [t1, T1Struct] = sequence_Recovery(HW, Seq);

            %Pulls out equilibrium signal intensity M0 from fit_exp result
            m0 = NaN;
            if isstruct(T1Struct) && isfield(T1Struct, 'xminSingle') && ~isempty(T1Struct.xminSingle)
                m0 = T1Struct.xminSingle(1);
            end

            %Pulls out R2 fit quality from fit_exp result
            r2Fit = mri_relaxometry.RelaxationAnalyzer.computeFitR2(T1Struct);
            %M0_map is left empty in 0D mode since there is no 2D image, keeping the same fields as 2D mode
            res = struct('tau_s', t1, 'tau_std_s', NaN, 'R2_fit', r2Fit, 'M0', m0, 'map_s', [], 'M0_map', [], 'roiMask', []);
        end

        %Fast bulk 0D T2 measurement using CPMG echo train (whole sample, no 2D imaging)
        %Adapted from MagSpec Demo_T2.m (calls StandardFunctions/pdFunctions/get_T2.m)
        function res = measureT2_0D_Fast(hw, cfg)
            HW = hw.HW;
            Seq = struct(); TX = struct(); AQ = struct(); Grad = struct(); %#ok<NASGU>
            ResetStructs;

            Seq.T1Estimated              = cfg.T1Estimated_s;
            Seq.T2Estimated              = cfg.T2Estimated_s;
            %Leaving tEcho and tEchoTrain empty lets MagSpec pick optimal CPMG spacing automatically
            Seq.tEcho                    = [];
            Seq.tEchoTrain               = [];
            Seq.tAQFID                   = -1;
            Seq.plot                     = 0;
            Seq.RawData                  = 0;
            Seq.plotSeq                  = [];
            Seq.plotSeqTR                = [];
            Seq.ConsoleOut               = 0;
            %2 averages with phase cycling suppresses unwanted stimulated echoes (from Demo_T2.m)
            Seq.SeqAverage.average       = 2;
            Seq.SubtractEmptyMeasurement = 0;
            Seq.preparationPulse         = @Pulse_Rect;
            Seq.inversionPulse           = @Pulse_Rect;

            %Turns off fit_exp popup and keeps single-exponential fit only
            Seq.fitExp.hParent                = 0;
            Seq.fitExp.DoubleExp              = 0;
            Seq.fitExp.CorrectFrequencyOffset = 0;
            Seq.fitExp.CorrectFrequencyDrift  = 0;
            Seq.fitExp.FIDMean                = 0;

            %Runs MagSpec's get_T2 which acquires the CPMG echo train and fits T2 automatically
            [t2, T2Struct] = get_T2(HW, Seq);

            %Pulls out initial signal intensity M0 from fit_exp result
            m0 = NaN;
            if isstruct(T2Struct) && isfield(T2Struct, 'xminSingle') && numel(T2Struct.xminSingle) >= 2
                m0 = T2Struct.xminSingle(2);
            end

            %Pulls out R2 fit quality from fit_exp result
            r2Fit = mri_relaxometry.RelaxationAnalyzer.computeFitR2(T2Struct);
            %M0_map is left empty in 0D mode since there is no 2D image, keeping the same fields as 2D mode
            res = struct('tau_s', t2, 'tau_std_s', NaN, 'R2_fit', r2Fit, 'M0', m0, 'map_s', [], 'M0_map', [], 'roiMask', []);
        end

        %Fast 2D FLASH scan to measure MRI phase shift for temperature tracking (T1 > T2 > FLASH)
        %The scan does not last too long, this is to assure T1 and T2 values can be contonously acquired without temperature increasing too much
        %Adapted from lab script MR_Therm.m (calls MagSpec's sequence_Flash.m)
        function res = measureFlashPhase(hw, cfg)
            HW = hw.HW;
            Seq = struct(); TX = struct(); AQ = struct(); Grad = struct();
            ResetStructs;

            %FLASH timing parameters adapted from MR_Therm.m
            Seq.Loops                = 1;
            Seq.T1                   = cfg.T1Estimated_s;
            Seq.tEcho                = cfg.FlashTE_s;
            Seq.tRep                 = cfg.FlashTR_s;
            
            %Keep CorrectPhase OFF for fast 3.5 s FLASH frames so mini-FID jitter doesn't corrupt PRF phase
            Seq.CorrectPhase         = 0;
            Seq.CorrectPhaseDuration = 0.7e-3;
            Seq.LoopSaveAllData      = 1;

            %Keeps HW.fLarmor locked inside sequence_Flash so PRF phase doesn't jump mid-run
            Seq.Find_Frequency_interval = Inf;

            %Turns off all Pure Devices popups during the loop (from MR_Therm.m)
            Seq.plot      = 0;
            Seq.AQPlot    = 0;
            Seq.plotSeqAQ = 0;
            Seq.LoopPlot  = 0;

            %Uses the exact same 2D slice setup as T1 and T2 so phase maps line up pixel-for-pixel
            Seq.AQSlice = mri_relaxometry.RelaxometrySequences.configure2DSlice(cfg);
            Seq.AQSlice(1).excitationPulse = @Pulse_Rect;

            %Runs 2D FLASH sequence on MagSpec (from MR_Therm.m)
            [SeqLoop, hw.MySave] = sequence_Flash(HW, Seq, AQ, TX, Grad, hw.MySave);

            %Reads the reconstructed complex 2D image from dataLoop(end) or data
            if isfield(SeqLoop, 'dataLoop') && ~isempty(SeqLoop.dataLoop) && isfield(SeqLoop.dataLoop(end), 'ImageZ')
                imgComplex = squeeze(SeqLoop.dataLoop(end).ImageZ);
            elseif isfield(SeqLoop.data, 'ImageZ')
                imgComplex = squeeze(SeqLoop.data.ImageZ);
            else
                imgComplex = squeeze(SeqLoop.data.Image);
            end

            %Finds the 5.0 mm tube ROI and averages the complex ROI pixels before taking the angle
            %Complex averaging cancels random phase noise (same idea as MR_Therm.m)
            magMap   = abs(imgComplex);
            phaseMap = angle(imgComplex);
            roiMask  = mri_relaxometry.RelaxationAnalyzer.buildCapillarySafeROI(magMap, cfg.RoiRelThreshold);
            phaseRad = angle(mean(imgComplex(roiMask)));

            res = struct( ...
                'phase_rad',    phaseRad, ...
                'phaseMap_rad', phaseMap, ...
                'magMap',       magMap, ...
                'roiMask',      roiMask);
        end
    end

    %Private helper functions used only inside RelaxometrySequences
    methods (Static, Access = private)

        %Picks Inversion for short-T1 samples (nanoparticles) or Saturation for long-T1 (water) when set to 'Auto'
        function recoveryMode = resolveRecoveryMode(cfg)
            if strcmpi(cfg.T1Recovery2D, 'Auto')
                if cfg.T1Estimated_s <= 0.60
                    recoveryMode = 'Inversion';
                else
                    recoveryMode = 'Saturation';
                end
            else
                recoveryMode = cfg.T1Recovery2D;
            end
        end

        %Turns off all Pure Devices Spin-Echo plotting flags so timed loops stay stable
        function Seq = disableSpinEchoPlots(Seq)
            Seq.plotSeq             = [];
            Seq.plotSeqTR           = [];
            Seq.plotSeqEchoTrain    = [];
            Seq.LoopPlot            = 0;
            Seq.LoopPlotAverages    = 0;
            Seq.LoopPlotAll         = 0;
            Seq.LoopPlotLastAverage = 0;
            Seq.LoopSeqPlot         = 0;
        end

        %Builds the shared 2D slice geometry struct (adapted from Example_Spin_Echo_T1.m / T2.m)
        %Uses MagSpec's get_AlphaPhiTheta.m to rotate the slice into the chosen plane (e.g. 'zx')
        function aqSlice = configure2DSlice(cfg)
            aqSlice = struct();
            aqSlice.nRead              = cfg.MatrixSize2D;
            aqSlice.nPhase             = [1, cfg.MatrixSize2D, 1];
            aqSlice.HzPerPixMin        = 1500;
            aqSlice.sizeRead           = cfg.Fov2D_m;
            aqSlice.sizePhase          = [cfg.Fov2D_m, cfg.Fov2D_m, cfg.Fov2D_m];
            aqSlice.thickness          = cfg.SliceThickness_m;
            aqSlice.PhaseOS            = [1, cfg.PhaseOS2D, 1];
            aqSlice.plotkSpace         = 0;
            aqSlice.plotImage          = 0;
            aqSlice.plotPhase          = 0;
            aqSlice.ZeroFillWindowSize = 1.4;
            aqSlice.ZeroFillFactor     = 2;
            aqSlice = get_AlphaPhiTheta(aqSlice, cfg.Orientation2D);
            aqSlice.Center2OriginImage = [cfg.SliceOffset_m, 0, 0];
        end
    end
end