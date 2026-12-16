% Main script to run timed sequential T1 -> T2 (-> optional FLASH Phase)
% acquisitions on the 0.5T MagSpec MRI alongside optional Osensa temperature
%
% Flow: Load saved defaults (1 = Run, 2 = Edit & Save) -> Connect MagSpec/Osensa
%       -> Timed loop [Freq Sweep -> Temp -> T1 -> T2 -> Optional FLASH -> CSV]
%       -> Save final .mat + summary plot (see README.md for more details and flow diagram)
%
% By: Mohit Singh Aulakh
% Supervisor: Dr. Carl Kumaradas

close all;

%Makes sure MATLAB can find the +mri_relaxometry package folder even if run from another directory
scriptDir = fileparts(mfilename('fullpath'));
if ~isempty(scriptDir)
    addpath(scriptDir);
end

%% 1. Load Saved Defaults (Press 1 to run, or 2 to change & save new defaults)
cfg = mri_relaxometry.ExperimentConfig();

%Optional: uncomment below to save directly to Google Drive (from MR_Therm.m)
%cfg.BaseOutputDir = 'G:\My Drive\MR_Thermometry\My runs';

%% 2. Run Timed Sequential Experiment
runner  = mri_relaxometry.SequentialExperimentRunner(cfg);
results = runner.run();

% Code is simplified so bottom manual entry no longer needed.
% The user can change settings in the ExperimentConfig() prompt above 
% The new settings will be saved as defaults for future runs.




%{

%% 1. Configure Experiment
%Calling ExperimentConfig() with no input prompts you to pick 1) Water or 2) Nanoparticles
cfg = mri_relaxometry.ExperimentConfig();

%Timing and acquisition mode
cfg.TotalDuration_s     = 600;     

%Total run time in seconds (600 s = 10 min)   
%'2D_Fast' (2D spatial map) or '0D_Fast' (bulk)
cfg.AcquisitionMode     = '2D_Fast';  
%Auto-update T1/T2 estimates as temperature changes
cfg.AutoUpdateEstimates = true;       

%2D slice settings (for 0.5 mm tube with 1 cm sample column at the bottom)
%Horizontal cross-section perpendicular to tube
cfg.Orientation2D    = 'zx';          
%10 mm x 10 mm FOV
cfg.Fov2D_m          = 0.010;         
%5 mm vertical slice inside the 1 cm sample
cfg.SliceThickness_m = 0.005;         
%Shift along Y (vertical) if tube is off-center
cfg.SliceOffset_m    = 0.000;         

%'Auto', 'Inversion', or 'Saturation'
cfg.T1Recovery2D     = 'Auto';        

%Optional Osensa temperature probe
%Set true when Osensa is connected
cfg.UseOsensa  = false;     

%Check Windows Device Manager for COM port          
cfg.OsensaPort = "COM3";              

%Optional 2D FLASH phase-shift thermometry (runs T1 -> T2 -> FLASH Phase each cycle)
%Set true during laser heating to also track MRI Delta T
cfg.UseFlashThermometry = false;      
%Output folder (defaults to <this folder>/output/<yyyy-MM-dd>/)

%Uncomment below to save directly to Google Drive (from MR_Therm.m):
%cfg.BaseOutputDir = 'G:\My Drive\MR_Thermometry\My runs';

%% 2. Run Timed Sequential T1 -> T2 Experiment
runner  = mri_relaxometry.SequentialExperimentRunner(cfg);
results = runner.run();

%}