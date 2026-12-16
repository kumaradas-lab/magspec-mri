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

            cycleIdx = 0;
            tStart = tic;

            while toc(tStart) < obj.Config.TotalDuration_s
                cycleIdx = cycleIdx + 1;
                fprintf('--- Cycle %d | Elapsed: %.1f / %.1f s ---\n', ...
                    cycleIdx, toc(tStart), obj.Config.TotalDuration_s);

                %Re-checks magnet Larmor frequency drift every FreqRecheckInterval_s seconds
                obj.Hardware.sweepFrequency(obj.Config.FreqRecheckInterval_s);
                %Reads Osensa temperature (returns NaN if Osensa is off)
                tempNow = obj.Hardware.readTemperature(cycleIdx);

                %Step 1: T1 measurement
                tT1Start = toc(tStart);
                t1Res = mri_relaxometry.RelaxometrySequences.measureT1(obj.Hardware, obj.Config);
                tT1End = toc(tStart);
                fprintf('  [T1] %.4f s (%.1f ms) | step took %.1f s\n', ...
                    t1Res.tau_s, t1Res.tau_s * 1e3, tT1End - tT1Start);

                %Step 2: T2 measurement
                tT2Start = toc(tStart);
                t2Res = mri_relaxometry.RelaxometrySequences.measureT2(obj.Hardware, obj.Config);
                tT2End = toc(tStart);
                fprintf('  [T2] %.4f s (%.1f ms) | step took %.1f s\n', ...
                    t2Res.tau_s, t2Res.tau_s * 1e3, tT2End - tT2Start);

                %Packages all data from this cycle and saves it to CSV right away
                entry = struct( ...
                    'cycle',         cycleIdx, ...
                    'Time_s',        0.5 * (tT1Start + tT2End), ...
                    'Time_T1_s',     0.5 * (tT1Start + tT1End), ...
                    'Time_T2_s',     0.5 * (tT2Start + tT2End), ...
                    'T1_s',          t1Res.tau_s, ...
                    'T1_std_s',      t1Res.tau_std_s, ...
                    'T1_M0',         t1Res.M0, ...
                    'T1_map_s',      t1Res.map_s, ...
                    'T1_M0_map',     t1Res.M0_map, ...
                    'T1_roiMask',    t1Res.roiMask, ...
                    'T2_s',          t2Res.tau_s, ...
                    'T2_std_s',      t2Res.tau_std_s, ...
                    'T2_M0',         t2Res.M0, ...
                    'T2_map_s',      t2Res.map_s, ...
                    'T2_M0_map',     t2Res.M0_map, ...
                    'T2_roiMask',    t2Res.roiMask, ...
                    'fLarmor_Hz',    obj.Hardware.HW.fLarmor, ...
                    'Temperature_C', tempNow);

                obj.Logger.recordCycle(entry);

                %Updates T1 and T2 estimates for the next cycle as sample temperature changes
                obj.updateEstimatesIfEnabled(t1Res.tau_s, t2Res.tau_s);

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
        %Keeps TEcho2D_s fixed so image contrast stays consistent across cycles
        function updateEstimatesIfEnabled(obj, t1_s, t2_s)
            if ~obj.Config.AutoUpdateEstimates
                return;
            end
            if isfinite(t1_s) && t1_s > 0
                obj.Config.T1Estimated_s = t1_s;
            end
            if isfinite(t2_s) && t2_s > 0
                obj.Config.T2Estimated_s = t2_s;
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