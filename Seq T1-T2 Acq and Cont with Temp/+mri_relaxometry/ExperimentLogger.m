% This code handles saving all the data collected during the experiment
% It creates the output folder, saves the CSV file after every cycle,
% saves a full .mat backup, and plots a summary figure at the end
% The date folder and run number naming is adapted from MR_Therm.m

classdef ExperimentLogger < handle

    properties
        Config
        SaveDir char
        BaseName char
        CsvPath char
        %File path for the voxel-by-voxel CSV (only written when SpatialMode is 'voxel')
        VoxelCsvPath char
        MatPath char
        FigPath char
        %File path for the Osensa vs. MRI FLASH temperature plot (only saved when FLASH is on)
        TempFigPath char

        %Creating empty column vectors to store the data from each cycle
        Time_s double = double.empty(0, 1)
        T1_s double = double.empty(0, 1)
        T1_std_s double = double.empty(0, 1)
        T1_R2 double = double.empty(0, 1)
        T2_s double = double.empty(0, 1)
        T2_std_s double = double.empty(0, 1)
        T2_R2 double = double.empty(0, 1)
        fLarmor_Hz double = double.empty(0, 1)

        %Osensa probe readings (average + Start/Mid/End + drift during each scan)
        Temperature_C double = double.empty(0, 1)
        OsensaTemp_Start_C double = double.empty(0, 1)
        OsensaTemp_Mid_C double = double.empty(0, 1)
        OsensaTemp_End_C double = double.empty(0, 1)
        OsensaDeltaT_Scan_C double = double.empty(0, 1)

        %Stores FLASH phase, unwrapped phase shift, and MRI PRF temperature change (from MR_Therm.m)
        FlashPhase_rad double = double.empty(0, 1)
        DeltaPhase_rad double = double.empty(0, 1)
        DeltaT_MRI_C double = double.empty(0, 1)

        CycleDetails struct = struct([])

        %Stores voxel-by-voxel rows when SpatialMode is set to 'voxel'
        VoxelTable table = table()
    end

    methods
        %Creates a folder with today's date and picks the next run number (run01, run02, ...)
        %Adapted from MR_Therm.m
        function obj = ExperimentLogger(cfg)
            obj.Config = cfg;

            todayFolder = char(datetime('now', 'Format', 'yyyy-MM-dd'));
            obj.SaveDir = fullfile(cfg.BaseOutputDir, todayFolder);
            if ~exist(obj.SaveDir, 'dir')
                mkdir(obj.SaveDir);
            end

            dateStr   = char(datetime('now', 'Format', 'yyyyMMdd'));
            cleanType = regexprep(cfg.SampleType, '[^a-zA-Z0-9]', '');
            cleanMode = regexprep(cfg.AcquisitionMode, '[^a-zA-Z0-9]', '');

            %Counts up until a free run number is found so old runs don't get overwritten
            runNum = 1;
            while true
                baseName = sprintf('%s_%s_%s_%ds_run%02d', ...
                    dateStr, cleanType, cleanMode, round(cfg.TotalDuration_s), runNum);
                csvPath = fullfile(obj.SaveDir, [baseName '.csv']);
                matPath = fullfile(obj.SaveDir, [baseName '.mat']);
                if ~exist(csvPath, 'file') && ~exist(matPath, 'file')
                    break;
                end
                runNum = runNum + 1;
            end

            obj.BaseName     = baseName;
            obj.CsvPath      = csvPath;
            obj.VoxelCsvPath = fullfile(obj.SaveDir, [baseName '_voxels.csv']);
            obj.MatPath      = matPath;
            obj.FigPath      = fullfile(obj.SaveDir, [baseName '_summary.png']);
            obj.TempFigPath  = fullfile(obj.SaveDir, [baseName '_temperature.png']);
        end

        %Saves each completed T1 and T2 cycle and updates the CSV right away
        %So even if the code is stopped early, all finished cycles are still saved
        function recordCycle(obj, entry)
            idx = numel(obj.Time_s) + 1;
            obj.Time_s(idx, 1)              = entry.Time_s;
            obj.T1_s(idx, 1)                = entry.T1_s;
            obj.T1_std_s(idx, 1)            = entry.T1_std_s;
            obj.T1_R2(idx, 1)               = entry.T1_R2;
            obj.T2_s(idx, 1)                = entry.T2_s;
            obj.T2_std_s(idx, 1)            = entry.T2_std_s;
            obj.T2_R2(idx, 1)               = entry.T2_R2;
            obj.fLarmor_Hz(idx, 1)          = entry.fLarmor_Hz;
            obj.Temperature_C(idx, 1)       = entry.Temperature_C;
            obj.OsensaTemp_Start_C(idx, 1)  = entry.OsensaTemp_Start_C;
            obj.OsensaTemp_Mid_C(idx, 1)    = entry.OsensaTemp_Mid_C;
            obj.OsensaTemp_End_C(idx, 1)    = entry.OsensaTemp_End_C;
            obj.OsensaDeltaT_Scan_C(idx, 1) = entry.OsensaDeltaT_Scan_C;

            %Stores raw FLASH phase and converts unwrapped phase shift into MRI Delta T (adapted from MR_Therm.m)
            obj.FlashPhase_rad(idx, 1) = entry.FlashPhase_rad;
            if obj.Config.UseFlashThermometry && all(isfinite(obj.FlashPhase_rad))
                unwrapped          = unwrap(obj.FlashPhase_rad);
                obj.DeltaPhase_rad = unwrapped - unwrapped(1);
                prfScale           = entry.Gamma_rad_per_T_s * obj.Config.PrfAlpha_per_C * entry.B0_T * obj.Config.FlashTE_s;
                obj.DeltaT_MRI_C   = obj.DeltaPhase_rad / prfScale;
            else
                obj.DeltaPhase_rad(idx, 1) = NaN;
                obj.DeltaT_MRI_C(idx, 1)   = NaN;
            end    

            if isempty(obj.CycleDetails)
                obj.CycleDetails = entry;
            else
                obj.CycleDetails(idx) = entry;
            end

            writetable(obj.getResultsTable(), obj.CsvPath);
            
            %If SpatialMode is 'voxel', also append every ROI pixel to the voxel CSV
            obj.appendVoxelRows(entry);
        end

        %Creates the CSV table with Time, T1, T2, fit quality, fLarmor 
        %plus optional Osensa Temperature and MRI FLASH Delta T and smaple info
        function resultsTable = getResultsTable(obj)
            nRows = numel(obj.Time_s);
            resultsTable = table( ...
                obj.Time_s, obj.T1_s, obj.T2_s, ...
                obj.T1_std_s, obj.T2_std_s, obj.T1_R2, obj.T2_R2, obj.fLarmor_Hz, ...
                'VariableNames', {'Time_s', 'T1_s', 'T2_s', ...
                                    'T1_std_s', 'T2_std_s', 'T1_R2', 'T2_R2', 'fLarmor_Hz'});

            if obj.Config.UseOsensa
                resultsTable.Temperature_C       = obj.Temperature_C;
                resultsTable.OsensaTemp_Start_C  = obj.OsensaTemp_Start_C;
                resultsTable.OsensaTemp_Mid_C    = obj.OsensaTemp_Mid_C;
                resultsTable.OsensaTemp_End_C    = obj.OsensaTemp_End_C;
                resultsTable.OsensaDeltaT_Scan_C = obj.OsensaDeltaT_Scan_C;
            end

            if obj.Config.UseFlashThermometry
                resultsTable.DeltaPhase_rad = obj.DeltaPhase_rad;
                resultsTable.DeltaT_MRI_C   = obj.DeltaT_MRI_C;
            end

            %Appends optional sample metadata so CSVs from different runs can be combined easily later
            resultsTable.SampleID   = repmat(string(obj.Config.SampleID), nRows, 1);
            resultsTable.Core_nm    = repmat(obj.Config.Core_nm, nRows, 1);
            resultsTable.Shell_nm   = repmat(obj.Config.Shell_nm, nRows, 1);
            resultsTable.Conc_mg_mL = repmat(obj.Config.Conc_mg_mL, nRows, 1);
            resultsTable.Conc_Fe_mM = repmat(obj.Config.Conc_Fe_mM, nRows, 1);
            resultsTable.ExpPhase   = repmat(string(obj.Config.ExpPhase), nRows, 1);
        end

        %Saves the final CSV and .mat backup (with 2D maps and M0 values)
        %Prints the mean T1 and T2 values and then plots the summary figure
        function saveFinal(obj, totalElapsed_s)
            resultsTable  = obj.getResultsTable();
            Time_s        = obj.Time_s;
            T1_s          = obj.T1_s;
            T2_s          = obj.T2_s;
            Temperature_C = obj.Temperature_C;
            cycleDetails  = obj.CycleDetails;
            cfg           = obj.Config;
            flashPhase_rad = obj.FlashPhase_rad;
            deltaPhase_rad = obj.DeltaPhase_rad;
            deltaT_MRI_C   = obj.DeltaT_MRI_C;
            
            %Includes voxelTable inside the .mat backup alongside the slice-averaged data
            voxelTable    = obj.VoxelTable;

            writetable(resultsTable, obj.CsvPath);

            save(obj.MatPath, 'resultsTable', 'voxelTable', 'Time_s', 'T1_s', 'T2_s', ...
                'Temperature_C', 'flashPhase_rad', 'deltaPhase_rad', 'deltaT_MRI_C', ...
                'cycleDetails', 'cfg');

            fprintf('\n========\n');
            fprintf(' Completed %d T1/T2 cycles in %.1f s.\n', numel(Time_s), totalElapsed_s);

            fprintf(' Mean T1 : %.4f +/- %.4f s (%.1f ms)\n', ...
                mean(T1_s, 'omitnan'), std(T1_s, 'omitnan'), mean(T1_s, 'omitnan') * 1e3);

            fprintf(' Mean T2 : %.4f +/- %.4f s (%.1f ms)\n', ...
                mean(T2_s, 'omitnan'), std(T2_s, 'omitnan'), mean(T2_s, 'omitnan') * 1e3);

            fprintf(' Saved CSV : %s\n', obj.CsvPath);
            
            %Prints the voxel CSV path if any voxel rows were recorded
            if ~isempty(obj.VoxelTable)
                fprintf(' Saved Vox : %s\n', obj.VoxelCsvPath);
            end
            
            fprintf(' Saved MAT : %s\n', obj.MatPath);
            fprintf('=========\n');

            obj.plotSummary();
            obj.plotTemperatureComparison();
        end
    end

    methods (Access = private)
        %Pulls out T1, T2, and M0 for every ROI pixel in this cycle and saves them to _voxels.csv
        %This lets us track spatial changes across the sample and compute voxel-by-voxel contrast later
        function appendVoxelRows(obj, entry)
            %Only runs when the user picked 'voxel' mode (skips in 'slice' mode)
            if ~strcmpi(strtrim(obj.Config.SpatialMode), 'voxel')
                return;
            end
            %Skips if we are in 0D mode since there are no 2D maps to extract voxels from
            if isempty(entry.T1_map_s) || isempty(entry.T2_map_s)
                return;
            end

                        %Combines T1 and T2 ROI masks (logical OR) so we keep every pixel inside
                        %the 5.0 mm OD (4.14 mm ID) NMR test tube
            mask = entry.T1_roiMask | entry.T2_roiMask;
            %Finds the (Row, Col) pixel coordinates and 1D index of every true pixel in the mask
            [Row, Col] = find(mask);
            linIdx = find(mask);
            nVox = numel(linIdx);
            if nVox == 0
                return;
            end

            %Repeats the cycle number and timestamp once per ROI voxel so every row has the same cycle/time
            voxCycle = repmat(entry.cycle, nVox, 1);
            voxTime  = repmat(entry.Time_s, nVox, 1);
            %Pulls each ROI pixel's fitted T1, T2, and M0 signal intensity from the 2D maps
            voxT1    = entry.T1_map_s(linIdx);
            voxT2    = entry.T2_map_s(linIdx);
            voxT1M0  = entry.T1_M0_map(linIdx);
            voxT2M0  = entry.T2_M0_map(linIdx);

            %Builds a MATLAB table for this cycle's voxels with exact CSV column headers
            %During a run the following error was encountered: Error using table: Duplicate dimension and variable name: 'Row'.
            %Therefore 'VoxelRow'/'VoxelCol' are used as MATLAB reserves 'Row' for table dimension names
            if obj.Config.UseOsensa
                voxTemp = repmat(entry.Temperature_C, nVox, 1);
                newRows = table(voxCycle, voxTime, Row, Col, voxT1, voxT2, voxT1M0, voxT2M0, voxTemp, ...
                    'VariableNames', {'Cycle', 'Time_s', 'VoxelRow', 'VoxelCol', 'T1_s', 'T2_s', 'T1_M0', 'T2_M0', 'Temperature_C'});
            else
                newRows = table(voxCycle, voxTime, Row, Col, voxT1, voxT2, voxT1M0, voxT2M0, ...
                    'VariableNames', {'Cycle', 'Time_s', 'VoxelRow', 'VoxelCol', 'T1_s', 'T2_s', 'T1_M0', 'T2_M0'});
            end

            %Appends this cycle's voxel rows to the bottom of VoxelTable
            if isempty(obj.VoxelTable)
                obj.VoxelTable = newRows;
            else
                obj.VoxelTable = [obj.VoxelTable; newRows];
            end

            %Updates the _voxels.csv file right away so finished cycles are safe even if stopped early
            writetable(obj.VoxelTable, obj.VoxelCsvPath);
        end

        %Plots T1 and T2 over time once the run is done (and the last 2D maps if using 2D mode)
        function plotSummary(obj)
            if isempty(obj.Time_s)
                return;
            end
            try
                hf = figure('Name', ['T1 & T2 Summary - ' obj.BaseName], ...
                    'Color', 'w', 'Position', [100, 100, 950, 650]);
                %Forces light theme on newer MATLAB versions so saved PNGs always have white axes
                if isprop(hf, 'Theme')
                    hf.Theme = 'light';
                end

                %If 2D maps exist, make a 2x2 grid; otherwise make a 2x1 grid
                has2DMaps = ~isempty(obj.CycleDetails) && ~isempty(obj.CycleDetails(end).T1_map_s);
                if has2DMaps
                    subplot(2, 2, 1);
                else
                    subplot(2, 1, 1);
                end
                plot(obj.Time_s, obj.T1_s * 1e3, '-o', 'LineWidth', 1.6, 'MarkerSize', 6);
                grid on;
                xlabel('Time (s)');
                ylabel('T1 (ms)');
                title(sprintf('T1 vs. Time (%s) - Mean: %.1f ms', ...
                    obj.Config.SampleType, mean(obj.T1_s, 'omitnan') * 1e3));

                if has2DMaps
                    subplot(2, 2, 3);
                else
                    subplot(2, 1, 2);
                end
                plot(obj.Time_s, obj.T2_s * 1e3, '-s', 'LineWidth', 1.6, ...
                    'MarkerSize', 6, 'Color', [0.85 0.33 0.10]);
                grid on;
                xlabel('Time (s)');
                ylabel('T2 (ms)');
                title(sprintf('T2 vs. Time (%s) - Mean: %.1f ms', ...
                    obj.Config.SampleType, mean(obj.T2_s, 'omitnan') * 1e3));

                %Plots the last acquired 2D T1 and T2 maps in ms
                if has2DMaps
                    subplot(2, 2, 2);
                    imagesc(obj.CycleDetails(end).T1_map_s.' * 1e3);
                    set(gca, 'YDir', 'normal');
                    axis equal tight;
                    colorbar;
                    title('Last Cycle 2D T1 Map (ms)');
                    xlabel('Read (px)');
                    ylabel('Phase (px)');

                    subplot(2, 2, 4);
                    imagesc(obj.CycleDetails(end).T2_map_s.' * 1e3);
                    set(gca, 'YDir', 'normal');
                    axis equal tight;
                    colorbar;
                    title('Last Cycle 2D T2 Map (ms)');
                    xlabel('Read (px)');
                    ylabel('Phase (px)');
                end

                saveas(hf, obj.FigPath);
                fprintf(' Saved Plot: %s\n', obj.FigPath);
            catch ME
                warning('Could not save summary figure: %s', ME.message);
            end
        end

        %Plots MRI FLASH PRF temperature alongside Osensa probe temperature when FLASH is enabled
        function plotTemperatureComparison(obj)
            if ~obj.Config.UseFlashThermometry || isempty(obj.Time_s)
                return;
            end

            hasMri    = any(isfinite(obj.DeltaT_MRI_C));
            hasOsensa = obj.Config.UseOsensa && any(isfinite(obj.Temperature_C));
            if ~hasMri && ~hasOsensa
                return;
            end

            try
                hf = figure('Name', ['Temperature Comparison - ' obj.BaseName], ...
                    'Color', 'w', 'Position', [150, 120, 850, 620]);
                
                %Forces light theme on newer MATLAB versions so saved PNGs always have white axes
                if isprop(hf, 'Theme')
                    hf.Theme = 'light';
                end

                if hasOsensa && hasMri
                    %Uses the first valid Osensa reading as T0 so MRI Delta T can be shown in deg C
                    firstIdx      = find(isfinite(obj.Temperature_C), 1, 'first');
                    T0_C          = obj.Temperature_C(firstIdx);
                    mriTemp_C     = T0_C + obj.DeltaT_MRI_C;
                    osensaDelta_C = obj.Temperature_C - T0_C;

                    %Top plot: Actual temperature (deg C) from Osensa vs. MRI FLASH
                    subplot(2, 1, 1);
                    plot(obj.Time_s, obj.Temperature_C, '-o', 'LineWidth', 1.6, 'MarkerSize', 6);
                    hold on;
                    plot(obj.Time_s, mriTemp_C, '-s', 'LineWidth', 1.6, 'MarkerSize', 6, ...
                        'Color', [0.85 0.33 0.10]);
                    hold off;
                    grid on;
                    xlabel('Time (s)');
                    ylabel('Temperature (\circC)');
                    title(sprintf('Osensa vs. MRI FLASH Temperature (%s)', obj.Config.SampleType));
                    legend({'Osensa Probe', 'MRI FLASH (T_0 + \DeltaT)'}, 'Location', 'best');

                    %Bottom plot: Temperature change (Delta T) from start of run
                    subplot(2, 1, 2);
                    plot(obj.Time_s, osensaDelta_C, '-o', 'LineWidth', 1.6, 'MarkerSize', 6);
                    hold on;
                    plot(obj.Time_s, obj.DeltaT_MRI_C, '-s', 'LineWidth', 1.6, 'MarkerSize', 6, ...
                        'Color', [0.85 0.33 0.10]);
                    yline(0, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
                    hold off;
                    grid on;
                    xlabel('Time (s)');
                    ylabel('\DeltaT (\circC)');

                    %Shows mean absolute difference between MRI and Osensa in the title
                    validBoth = isfinite(osensaDelta_C) & isfinite(obj.DeltaT_MRI_C);
                    if any(validBoth)
                        mae_C = mean(abs(obj.DeltaT_MRI_C(validBoth) - osensaDelta_C(validBoth)));
                        title(sprintf('Temperature Change \\DeltaT (Mean |MRI - Osensa|: %.2f \\circC)', mae_C));
                    else
                        title('Temperature Change \DeltaT from Run Start');
                    end
                    legend({'Osensa \DeltaT', 'MRI FLASH \DeltaT'}, 'Location', 'best');
                
                elseif hasMri
                    %If Osensa is off, just plot MRI FLASH Delta T on its own
                    plot(obj.Time_s, obj.DeltaT_MRI_C, '-s', 'LineWidth', 1.6, 'MarkerSize', 6, ...
                        'Color', [0.85 0.33 0.10]);
                    hold on;
                    yline(0, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
                    hold off;
                    grid on;
                    xlabel('Time (s)');
                    ylabel('\DeltaT_{MRI} (\circC)');
                    title(sprintf('MRI FLASH Temperature Change (%s)', obj.Config.SampleType));
                    legend({'MRI FLASH \DeltaT'}, 'Location', 'best');
                
                else
                    %Fallback if FLASH returned NaNs but Osensa has valid readings
                    plot(obj.Time_s, obj.Temperature_C, '-o', 'LineWidth', 1.6, 'MarkerSize', 6);
                    grid on;
                    xlabel('Time (s)');
                    ylabel('Temperature (\circC)');
                    title(sprintf('Osensa Temperature (%s)', obj.Config.SampleType));
                    legend({'Osensa Probe'}, 'Location', 'best');
                end

                saveas(hf, obj.TempFigPath);
                fprintf(' Saved Temp: %s\n', obj.TempFigPath);
            catch ME
                warning('Could not save temperature comparison figure: %s', ME.message);
            end
        end
    end
end