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
        MatPath char
        FigPath char

        %Creating empty column vectors to store the data from each cycle
        Time_s double = double.empty(0, 1)
        T1_s double = double.empty(0, 1)
        T2_s double = double.empty(0, 1)
        Temperature_C double = double.empty(0, 1)
        CycleDetails struct = struct([])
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

            obj.BaseName = baseName;
            obj.CsvPath  = csvPath;
            obj.MatPath  = matPath;
            obj.FigPath  = fullfile(obj.SaveDir, [baseName '_summary.png']);
        end

        %Saves each completed T1 and T2 cycle and updates the CSV right away
        %So even if the code is stopped early, all finished cycles are still saved
        function recordCycle(obj, entry)
            idx = numel(obj.Time_s) + 1;
            obj.Time_s(idx, 1)        = entry.Time_s;
            obj.T1_s(idx, 1)          = entry.T1_s;
            obj.T2_s(idx, 1)          = entry.T2_s;
            obj.Temperature_C(idx, 1) = entry.Temperature_C;

            if isempty(obj.CycleDetails)
                obj.CycleDetails = entry;
            else
                obj.CycleDetails(idx) = entry;
            end

            writetable(obj.getResultsTable(), obj.CsvPath);
        end

        %Creates the CSV table with Time, T1, T2 , and Temperature if Osensa is turned on
        function resultsTable = getResultsTable(obj)
            Time_s        = obj.Time_s;
            T1_s          = obj.T1_s;
            T2_s          = obj.T2_s;
            Temperature_C = obj.Temperature_C;

            if obj.Config.UseOsensa
                resultsTable = table(Time_s, T1_s, T2_s, Temperature_C);
            else
                resultsTable = table(Time_s, T1_s, T2_s);
            end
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

            writetable(resultsTable, obj.CsvPath);
            save(obj.MatPath, 'resultsTable', 'Time_s', 'T1_s', 'T2_s', ...
                'Temperature_C', 'cycleDetails', 'cfg');

            fprintf('\n============================================================\n');
            fprintf(' Completed %d T1/T2 cycles in %.1f s.\n', numel(Time_s), totalElapsed_s);
            fprintf(' Mean T1 : %.4f +/- %.4f s (%.1f ms)\n', ...
                mean(T1_s, 'omitnan'), std(T1_s, 'omitnan'), mean(T1_s, 'omitnan') * 1e3);
            fprintf(' Mean T2 : %.4f +/- %.4f s (%.1f ms)\n', ...
                mean(T2_s, 'omitnan'), std(T2_s, 'omitnan'), mean(T2_s, 'omitnan') * 1e3);
            fprintf(' Saved CSV : %s\n', obj.CsvPath);
            fprintf(' Saved MAT : %s\n', obj.MatPath);
            fprintf('============================================================\n');

            obj.plotSummary();
        end
    end

    methods (Access = private)
        %Plots T1 and T2 over time once the run is done (and the last 2D maps if using 2D mode)
        function plotSummary(obj)
            if isempty(obj.Time_s)
                return;
            end
            try
                hf = figure('Name', ['T1 & T2 Summary - ' obj.BaseName], ...
                    'Color', 'w', 'Position', [100, 100, 950, 650]);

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
    end
end