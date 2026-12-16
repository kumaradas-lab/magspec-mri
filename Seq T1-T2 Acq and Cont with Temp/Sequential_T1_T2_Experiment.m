% Main script to run timed sequential T1 > T2 acquisitions on the 0.5T MagSpec MRI
% By: Mohit Singh Aulakh
% Supervisor: Dr. Carl Kumaradas
%
% Uses the classes inside +mri_relaxometry/:
%   1. ExperimentConfig           - Sample presets, interactive prompt, and settings
%   2. MagSpecHardware            - LoadSystem, frequency drift sweep, and Osensa probe
%   3. RelaxometrySequences       - 2D RARE/TSE and 0D Inversion-Snapshot/CPMG sequences
%   4. RelaxationAnalyzer         - Narrow-tube ROI detection and fit_exp curve fitting
%   5. ExperimentLogger           - Saves CSV every cycle, .mat backup, and summary plot
%   6. SequentialExperimentRunner - Main timed T1 -> T2 loop with auto-updating estimates

close all;

%Makes sure MATLAB can find the +mri_relaxometry package folder even if run from another directory
scriptDir = fileparts(mfilename('fullpath'));
if ~isempty(scriptDir)
    addpath(scriptDir);
end

%% 1. Configure Experiment
%Calling ExperimentConfig() with no input prompts you to pick 1) Water or 2) Nanoparticles
cfg = mri_relaxometry.ExperimentConfig();

%Timing and acquisition mode
cfg.TotalDuration_s     = 600;        %Total run time in seconds (600 s = 10 min)
cfg.AcquisitionMode     = '2D_Fast';  %'2D_Fast' (2D spatial map) or '0D_Fast' (bulk)
cfg.AutoUpdateEstimates = true;       %Auto-update T1/T2 estimates as temperature changes

%2D slice settings (for 0.5 mm tube with 1 cm sample column at the bottom)
cfg.Orientation2D    = 'zx';          %Horizontal cross-section perpendicular to tube
cfg.Fov2D_m          = 0.010;         %10 mm x 10 mm FOV
cfg.SliceThickness_m = 0.005;         %5 mm vertical slice inside the 1 cm sample
cfg.SliceOffset_m    = 0.000;         %Shift along Y (vertical) if tube is off-center
cfg.T1Recovery2D     = 'Auto';        %'Auto', 'Inversion', or 'Saturation'

%Optional Osensa temperature probe
cfg.UseOsensa  = false;               %Set true when Osensa is connected
cfg.OsensaPort = "COM3";              %Check Windows Device Manager for COM port

%Output folder (defaults to <this folder>/output/<yyyy-MM-dd>/)

%Uncomment below to save directly to Google Drive (from MR_Therm.m):
%cfg.BaseOutputDir = 'G:\My Drive\MR_Thermometry\My runs';

%% 2. Run Timed Sequential T1 -> T2 Experiment
runner  = mri_relaxometry.SequentialExperimentRunner(cfg);
results = runner.run();