% This code runs the main timed sequential T1 > T2 > T1 > T2 loop
% It connects all the other classes (Config, Hardware, Sequences, Logger)
% and also auto-updates T1 and T2 estimates between cycles if enabled

classdef SequentialExperimentRunner < handle

    %Holds the three helper objects used during the run so all methods here can access them
    properties
        %Stores all experiment settings (from ExperimentConfig)
        Config
        %Handles saving CSV, .mat, and summary plot (from ExperimentLogger)
        Logger
        %Holds live MagSpec MRI and Osensa connections (from MagSpecHardware)
        Hardware
    end
    
    methods
        %Checks that all config values are valid before starting
        function obj = SequentialExperimentRunner(cfg)
            cfg.validate();
            obj.Config = cfg;
        end

        %Main timed loop that alternates T1 and T2 until TotalDuration_s is reached
        function results = run(obj)
            obj.Logger = mri_relaxometry.ExperimentLogger(obj.Config);
            obj.Config.printSummary(obj.Logger.CsvPath);

            %Connects to MagSpec MRI and optional Osensa probe
            %onCleanup makes sure Osensa COM port is closed even if stopped with Ctrl+C
            obj.Hardware = mri_relaxometry.MagSpecHardware(obj.Config);
            cleanupGuard = onCleanup(@() obj.Hardware.closeOsensa());

            %Lets you know right away that Larmor frequency stays locked during FLASH PRF runs
            if obj.Config.UseFlashThermometry
                fprintf('FLASH PRF active: locking Larmor frequency at %.6f MHz for this run.\n', ...
                    obj.Hardware.HW.fLarmor / 1e6);
            end

            cycleIdx = 0;
            tStart = tic;

            while toc(tStart) < obj.Config.TotalDuration_s
                cycleIdx = cycleIdx + 1;
                fprintf('--- Cycle %d | Elapsed: %.1f / %.1f s ---\n', ...
                    cycleIdx, toc(tStart), obj.Config.TotalDuration_s);

                %Only re-center Larmor frequency mid-run when FLASH PRF thermometry is OFF
                %When FLASH is ON, fLarmor must stay locked (just like MR_Therm.m) or PRF phase jumps
                if ~obj.Config.UseFlashThermometry
                    obj.Hardware.sweepFrequency(obj.Config.FreqRecheckInterval_s);
                end

                %Reads Osensa temperature at start of cycle (before T1; returns NaN if Osensa is off)
                tempStart = obj.Hardware.readTemperature(cycleIdx);

                %Step 1: T1 measurement
                tT1Start = toc(tStart);
                t1Res = mri_relaxometry.RelaxometrySequences.measureT1(obj.Hardware, obj.Config);
                tT1End = toc(tStart);
                fprintf('  [T1] %.4f s (%.1f ms) | R2 = %.4f | step took %.1f s\n', ...
                    t1Res.tau_s, t1Res.tau_s * 1e3, t1Res.R2_fit, tT1End - tT1Start);

                %Reads Osensa temperature at midpoint (between T1 and T2)
                tempMid = obj.Hardware.readTemperature(cycleIdx);

                %Step 2: T2 measurement
                tT2Start = toc(tStart);
                t2Res = mri_relaxometry.RelaxometrySequences.measureT2(obj.Hardware, obj.Config);
                tT2End = toc(tStart);
                fprintf('  [T2] %.4f s (%.1f ms) | R2 = %.4f | step took %.1f s\n', ...
                    t2Res.tau_s, t2Res.tau_s * 1e3, t2Res.R2_fit, tT2End - tT2Start);

                %The following is an optional step to measure MRI phase shift for temperature tracking (T1 > T2 > FLASH)
                %Step 3: 2D FLASH scan for MRI phase-shift thermometry (from MR_Therm.m)
                flashPhase    = NaN;
                flashPhaseMap = [];
                if obj.Config.UseFlashThermometry
                    tFStart  = toc(tStart);
                    flashRes = mri_relaxometry.RelaxometrySequences.measureFlashPhase(obj.Hardware, obj.Config);
                    tFEnd    = toc(tStart);
                    flashPhase    = flashRes.phase_rad;
                    flashPhaseMap = flashRes.phaseMap_rad;
                    fprintf('  [FLASH] Phase = %.4f rad | step took %.1f s\n', ...
                        flashPhase, tFEnd - tFStart);
                end

                %Reads Osensa temperature at end of cycle (after T2 / FLASH)
                tempEnd = obj.Hardware.readTemperature(cycleIdx);

                %Averages the 3 readings for Temperature_C and computes temperature drift within this scan
                tempMean  = mean([tempStart, tempMid, tempEnd], 'omitnan');
                tempDrift = tempEnd - tempStart;
                if obj.Config.UseOsensa
                    fprintf('  [Osensa] Start = %.2f C | Mid = %.2f C | End = %.2f C | dT_scan = %.2f C\n', ...
                        tempStart, tempMid, tempEnd, tempDrift);
                end

                %Obtaining gyromagnetic ratio  
                %Gyromagnetic ratio is acquired from MagSpec's HW.Gamma.H1 (in rad/s/T)
                if isfield(obj.Hardware.HW, 'Gamma') && isfield(obj.Hardware.HW.Gamma, 'H1')
                    gammaH1 = obj.Hardware.HW.Gamma.H1;
                else
                    gammaH1 = 2 * pi * 42.577478518e6;
                end
                %Calculates the B0 field in Tesla from the Larmor frequency and gyromagnetic ratio
                %B0 field strength (used for PRF Delta T)
                if isfield(obj.Hardware.HW, 'B0') && ~isempty(obj.Hardware.HW.B0)
                    b0Field = obj.Hardware.HW.B0;
                else
                    b0Field = obj.Hardware.HW.fLarmor / (gammaH1 / (2 * pi));
                end

                %Packages all data from this cycle and saves it to CSV right away
                entry = struct( ...
                    'cycle',               cycleIdx, ...
                    'Time_s',              0.5 * (tT1Start + tT2End), ...
                    'Time_T1_s',           0.5 * (tT1Start + tT1End), ...
                    'Time_T2_s',           0.5 * (tT2Start + tT2End), ...
                    'T1_s',                t1Res.tau_s, ...
                    'T1_std_s',            t1Res.tau_std_s, ...
                    'T1_R2',               t1Res.R2_fit, ...
                    'T1_M0',               t1Res.M0, ...
                    'T1_map_s',            t1Res.map_s, ...
                    'T1_M0_map',           t1Res.M0_map, ...
                    'T1_roiMask',          t1Res.roiMask, ...
                    'T2_s',                t2Res.tau_s, ...
                    'T2_std_s',            t2Res.tau_std_s, ...
                    'T2_R2',               t2Res.R2_fit, ...
                    'T2_M0',               t2Res.M0, ...
                    'T2_map_s',            t2Res.map_s, ...
                    'T2_M0_map',           t2Res.M0_map, ...
                    'T2_roiMask',          t2Res.roiMask, ...
                    'fLarmor_Hz',          obj.Hardware.HW.fLarmor, ...
                    'Temperature_C',       tempMean, ...
                    'OsensaTemp_Start_C',  tempStart, ...
                    'OsensaTemp_Mid_C',    tempMid, ...
                    'OsensaTemp_End_C',    tempEnd, ...
                    'OsensaDeltaT_Scan_C', tempDrift, ...
                    'FlashPhase_rad',      flashPhase, ...
                    'FlashPhaseMap',       flashPhaseMap, ...
                    'Gamma_rad_per_T_s',   gammaH1, ...
                    'B0_T',                b0Field);

                obj.Logger.recordCycle(entry);

                %Updates T1 and T2 estimates for the next cycle only if the fit quality R^2 is good
                obj.updateEstimatesIfEnabled(t1Res.tau_s, t1Res.R2_fit, t2Res.tau_s, t2Res.R2_fit);

                if toc(tStart) >= obj.Config.TotalDuration_s
                    break;
                end

                %In 0D_Fast mode, wait 3 x T1 after CPMG so spins relax before the next T1 scan
                obj.waitForRecoveryIfNeeded(tStart);
            end

            %Saves final CSV, .mat backup, and summary plot
            obj.Logger.saveFinal(toc(tStart));

            results = struct( ...
                'Table',        obj.Logger.getResultsTable(), ...
                'CycleDetails', obj.Logger.CycleDetails, ...
                'CsvPath',      obj.Logger.CsvPath, ...
                'VoxelCsvPath', obj.Logger.VoxelCsvPath, ...
                'MatPath',      obj.Logger.MatPath, ...
                'FigPath',      obj.Logger.FigPath);
        end
    end

    methods (Access = private)
        %If AutoUpdateEstimates is true, replaces estimates with the newly measured T1 and T2
        %Skips updating if the fit R^2 is below 0.85 so a noisy scan never spirals scan timing
        function updateEstimatesIfEnabled(obj, t1_s, t1_r2, t2_s, t2_r2)
            if ~obj.Config.AutoUpdateEstimates
                return;
            end
            if isfinite(t1_s) && t1_s > 0 && isfinite(t1_r2) && t1_r2 >= 0.85
                obj.Config.T1Estimated_s = min(max(t1_s, 0.02), 6.0);
            end
            if isfinite(t2_s) && t2_s > 0 && isfinite(t2_r2) && t2_r2 >= 0.85
                obj.Config.T2Estimated_s = min(max(t2_s, 0.002), 5.0);
            end
        end

        %Waits for longitudinal spin recovery between cycles in 0D_Fast mode
        function waitForRecoveryIfNeeded(obj, tStart)
            if ~strcmpi(strtrim(obj.Config.AcquisitionMode), '0D_Fast')
                return;
            end
            remaining = max(0, obj.Config.TotalDuration_s - toc(tStart));
            tRecover  = min(3.0 * obj.Config.T1Estimated_s, remaining);
            if tRecover > 0.05 && (toc(tStart) + tRecover < obj.Config.TotalDuration_s)
                pause(tRecover);
            end
        end
    end
end