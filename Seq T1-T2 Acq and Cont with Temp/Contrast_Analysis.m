% This code is used to do Contrast Analysis comparing a clean water baseline run against a nanoparticle sample run
% It lets the user pick both data files (.csv or .mat) and calculates T1/T2 contrast,
% relaxation rate enhancements (Delta R1, Delta R2), R2/R1 ratio, and heating rate
%
% By: Mohit Singh Aulakh
% Supervisor: Dr. Carl Kumaradas

% clearing all varaible in the workspace and closing all figures
clear; clc; close all;

%% 1. Pick Water Baseline and Nanoparticle Sample Files
%Starts the file picker inside the local output folder if it exists
scriptDir  = fileparts(mfilename('fullpath'));
defaultDir = fullfile(scriptDir, 'output');
if ~exist(defaultDir, 'dir')
    defaultDir = scriptDir;
end

%Prompts the user to pick the clean water baseline file (.csv or .mat)
[waterFile, waterDir] = uigetfile({'*.csv;*.mat', 'MRI Run Files (*.csv, *.mat)'}, ...
    'Select CLEAN WATER Baseline File', defaultDir);
if isequal(waterFile, 0)
    disp('Cancelled: no water file selected.');
    return;
end
waterPath = fullfile(waterDir, waterFile);

%Prompts the user to pick the nanoparticle sample file (.csv or .mat)
[sampleFile, sampleDir] = uigetfile({'*.csv;*.mat', 'MRI Run Files (*.csv, *.mat)'}, ...
    'Select NANOPARTICLE Sample File', waterDir);
if isequal(sampleFile, 0)
    disp('Cancelled: no sample file selected.');
    return;
end
samplePath = fullfile(sampleDir, sampleFile);

%% 2. Load Data & Compute Water Baseline Averages
%Loads both files into MATLAB tables using the helper (bottom of this script
waterTbl  = loadRunTable(waterPath);
sampleTbl = loadRunTable(samplePath);

%Uses the mean water T1 and T2 across the baseline run (ignoring any NaN values)
waterT1_s = mean(waterTbl.T1_s, 'omitnan');
waterT2_s = mean(waterTbl.T2_s, 'omitnan');

%Why use relaxation rates instead of relaxation times?
%We convert T1 and T2 into relaxation rates (R1 = 1/T1, R2 = 1/T2 in s^-1):
%Relaxation times don't add linearly, but rates do: R = R_water + r * C
%Delta R1 and Delta R2 scale linearly with concentration C (slope = relaxivity r1, r2)
%Shows true contrast strength (e.g. 200 ms to 20 ms is 10x stronger, even though both are 90% drops)
%Concentration cancels out in Delta R2 / Delta R1 = r2 / r1, letting us compare core/shell ratios directly:
%  * Low     (~ 1 - 2 )   = favors T1 (bright) contrast
%  * High    (    > 10)   = favors T2 (dark) contrast
%  * Middle  (  2 - 10)   = dual T1/T2 contrast

%Converts water relaxation times into relaxation rates: R1 = 1/T1 and R2 = 1/T2 (in s^-1)
waterR1 = 1 / waterT1_s;
waterR2 = 1 / waterT2_s;

%% 3. Compute Contrast Metrics for Each Sample Cycle
Time_s = sampleTbl.Time_s;
T1_s   = sampleTbl.T1_s;
T2_s   = sampleTbl.T2_s;

%Sample relaxation rates (element wise ./ divides 1 by every row in the column)
R1_sample = 1 ./ T1_s;
R2_sample = 1 ./ T2_s;

%Relaxation rate enhancement vs. water (Delta R1 and Delta R2 in s^-1)
%Higher Delta R1 means stronger T1 brightening; higher Delta R2 means stronger T2 darkening
DeltaR1 = R1_sample - waterR1;
DeltaR2 = R2_sample - waterR2;

%Delta R2 / Delta R1 ratio helps compare whether the shell/core ratio favors T1 or T2 contrast
Ratio_dR2_dR1 = DeltaR2 ./ DeltaR1;

%Percent change in T1 and T2 relative to clean water
T1_Contrast_pct = 100 * (waterT1_s - T1_s) / waterT1_s;
T2_Contrast_pct = 100 * (waterT2_s - T2_s) / waterT2_s;

%Checks if Osensa temperature was logged so compute temperature rise and heating rate can be computed
hasTemp = ismember('Temperature_C', sampleTbl.Properties.VariableNames) && ...
    any(isfinite(sampleTbl.Temperature_C));

if hasTemp
    Temperature_C = sampleTbl.Temperature_C;
    DeltaT_C      = Temperature_C - Temperature_C(1);
    %Overall heating rate in deg C / min across the run
    dt_min        = (Time_s(end) - Time_s(1)) / 60;
    if dt_min > 0
        heatingRate_C_per_min = (Temperature_C(end) - Temperature_C(1)) / dt_min;
    else
        heatingRate_C_per_min = NaN;
    end
else
    Temperature_C         = nan(size(Time_s));
    DeltaT_C              = nan(size(Time_s));
    heatingRate_C_per_min = NaN;
end


%% 4. Print Summary & Export Contrast CSV
%Builds the output table with all contrast metrics (adds Temperature if Osensa was logged)
if hasTemp
    contrastTbl = table(Time_s, T1_s, T2_s, R1_sample, R2_sample, ...
        DeltaR1, DeltaR2, Ratio_dR2_dR1, T1_Contrast_pct, T2_Contrast_pct, ...
        Temperature_C, DeltaT_C);
else
    contrastTbl = table(Time_s, T1_s, T2_s, R1_sample, R2_sample, ...
        DeltaR1, DeltaR2, Ratio_dR2_dR1, T1_Contrast_pct, T2_Contrast_pct);
end

%Saves the contrast CSV and figure right next to the nanoparticle sample file
[~, sampleBase, ~] = fileparts(samplePath);
outCsvPath = fullfile(sampleDir, [sampleBase '_contrast.csv']);
outFigPath = fullfile(sampleDir, [sampleBase '_contrast.png']);
writetable(contrastTbl, outCsvPath);

%Prints a clean summary of water baseline, sample contrast, and heating rate
fprintf('=======\n');
fprintf(' Contrast Analysis Summary\n');
fprintf(' Water Baseline  : %s\n', waterFile);
fprintf('   Water T1 / T2 : %.3f s / %.3f s (R1 = %.3f, R2 = %.3f s^-1)\n', ...
    waterT1_s, waterT2_s, waterR1, waterR2);

fprintf(' Sample Run      : %s\n', sampleFile);

fprintf('   Mean T1 / T2  : %.3f s / %.3f s\n', ...
    mean(T1_s, 'omitnan'), mean(T2_s, 'omitnan'));

fprintf('   Mean Delta R1 : %.3f s^-1 (T1 Contrast: %.1f%%)\n', ...
    mean(DeltaR1, 'omitnan'), mean(T1_Contrast_pct, 'omitnan'));

fprintf('   Mean Delta R2 : %.3f s^-1 (T2 Contrast: %.1f%%)\n', ...
    mean(DeltaR2, 'omitnan'), mean(T2_Contrast_pct, 'omitnan'));

fprintf('   Mean dR2/dR1  : %.2f\n', mean(Ratio_dR2_dR1, 'omitnan'));

if hasTemp
    fprintf('   Temp Change   : %.2f -> %.2f C (Rate: %.2f C/min)\n', ...
        Temperature_C(1), Temperature_C(end), heatingRate_C_per_min);
end

fprintf(' Saved CSV       : %s\n', outCsvPath);
fprintf('=======\n');

%% 5. Plotting Contrast Results
hf = figure('Name', ['Contrast Analysis - ' sampleBase], ...
    'Color', 'w', 'Position', [80, 80, 1050, 700]);

%Plot 1: Delta R1 (left axis) and Delta R2 (right axis) vs. Time
%Using two Y-axes keeps both curves readable even when Delta R2 >> Delta R1

%Left y - axis
subplot(2, 2, 1);
yyaxis left
plot(Time_s, DeltaR1, '-o', 'LineWidth', 1.6, 'MarkerSize', 6);
ylabel('\DeltaR_1 (s^{-1})');

%Right y - axis
yyaxis right
plot(Time_s, DeltaR2, '-s', 'LineWidth', 1.6, 'MarkerSize', 6);
ylabel('\DeltaR_2 (s^{-1})');
grid on;

xlabel('Time (s)');
title('Relaxation Rate Enhancement vs. Water');

%Plot 2: Delta R2 / Delta R1 ratio over time
subplot(2, 2, 2);
plot(Time_s, Ratio_dR2_dR1, '-d', 'LineWidth', 1.6, 'MarkerSize', 6, 'Color', [0.49 0.18 0.56]);
grid on;

xlabel('Time (s)');
ylabel('\DeltaR_2 / \DeltaR_1');
title(sprintf('\\DeltaR_2 / \\DeltaR_1 Ratio (Mean: %.2f)', mean(Ratio_dR2_dR1, 'omitnan')));

%Plot 3: Percent T1 and T2 Contrast vs. Water
subplot(2, 2, 3);
plot(Time_s, T1_Contrast_pct, '-o', 'LineWidth', 1.6, 'MarkerSize', 6, 'DisplayName', 'T1 Contrast (%)');
hold on;

plot(Time_s, T2_Contrast_pct, '-s', 'LineWidth', 1.6, 'MarkerSize', 6, 'DisplayName', 'T2 Contrast (%)');
grid on;

xlabel('Time (s)');
ylabel('Contrast vs. Water (%)');
title('T1 & T2 Percent Contrast vs. Water');
legend('Location', 'best');

%Plot 4: If Osensa temperature was logged, plot Delta R1/R2 vs. Temperature
%Otherwise plot raw Sample T1 and T2 vs. Water baseline
subplot(2, 2, 4);
if hasTemp
    %Left y - axis
    yyaxis left
    plot(Temperature_C, DeltaR1, '-o', 'LineWidth', 1.6, 'MarkerSize', 6);
    ylabel('\DeltaR_1 (s^{-1})');
    %Right y - axis
    yyaxis right
    plot(Temperature_C, DeltaR2, '-s', 'LineWidth', 1.6, 'MarkerSize', 6);
    ylabel('\DeltaR_2 (s^{-1})');
    grid on;

    xlabel('Temperature (^\circC)');
    title(sprintf('Contrast vs. Temp (Heating: %.2f ^\\circC/min)', heatingRate_C_per_min));

else
    plot(Time_s, T1_s * 1e3, '-o', 'LineWidth', 1.6, 'MarkerSize', 6, 'DisplayName', 'Sample T1');
    hold on;

    plot(Time_s, T2_s * 1e3, '-s', 'LineWidth', 1.6, 'MarkerSize', 6, 'DisplayName', 'Sample T2');
    grid on;

    xlabel('Time (s)');
    ylabel('Relaxation Time (ms)');
    title('Sample T1 & T2 vs. Time');
    legend('Location', 'best');
end

saveas(hf, outFigPath);
fprintf(' Saved Plot      : %s\n', outFigPath);

%% Helper: Load either a .csv or .mat run file into a standard table
function tbl = loadRunTable(filePath)
    [~, ~, ext] = fileparts(filePath);
    if strcmpi(ext, '.csv')
        tbl = readtable(filePath);
        
    elseif strcmpi(ext, '.mat')
        %Loads resultsTable from .mat backup (falls back to voxelTable if present)
        data = load(filePath);
        if isfield(data, 'resultsTable') && ~isempty(data.resultsTable)
            tbl = data.resultsTable;
        elseif isfield(data, 'voxelTable') && ~isempty(data.voxelTable)
            tbl = data.voxelTable;
        else
            error('MAT file "%s" does not contain resultsTable or voxelTable.', filePath);
        end
    else
        error('Unsupported file type "%s". Please pick a .csv or .mat file.', ext);
    end

    %Verifies the loaded file has the required Time_s, T1_s, and T2_s columns
    requiredCols = {'Time_s', 'T1_s', 'T2_s'};
    if ~all(ismember(requiredCols, tbl.Properties.VariableNames))
        error('File "%s" is missing required columns (Time_s, T1_s, T2_s).', filePath);
    end
end