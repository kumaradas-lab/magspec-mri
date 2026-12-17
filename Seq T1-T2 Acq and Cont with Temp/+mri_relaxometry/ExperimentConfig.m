% This is the main file that keeps all main settings and sample presets for:
% Sequential T1/T2 acquisition alongside Temperature
% By: Mohit Singh Aulakh
% Supervisoer: Dr. Carl Kumaradas
%
% Hardware Used:
%           0.5T MagSpec benchtop MRI
%           Osenssa Temperature Probe
%
% The goal is to have one place where key parameters can be adjusted
% And different mode (0D/ 2D) for acquisiont can be chosen
%
% Parts of the code are taken from MAGSPEC demo codes 


classdef ExperimentConfig
    properties

        %Sample type either water or the particles
        SampleType char = 'nanoparticles'
        
        %Optional sample metadata saved into the CSV so runs are easy to compare later
        %Leave blank or NaN if not needed (for example, water baseline runs)
        SampleID char = ''
        Core_nm (1,1) double = NaN
        Shell_nm (1,1) double = NaN
        Conc_mg_mL (1,1) double = NaN
        Conc_Fe_mM (1,1) double = NaN
        ExpPhase char = ''  
        
        %Duration for how long the code runs 
        TotalDuration_s (1,1) double = 600
        %Either run 2D imaging or 0D bulk relaxometry
        AcquisitionMode char = '2D_Fast'

        %Choose 'slice' (1 averaged T1/T2 per cycle) or 'voxel' (export every ROI voxel to CSV)
        SpatialMode char = 'slice'

        %Initial Estimated values for T1 and T2 and TE_2D
        %Allows MRI system to know what rime to scan
        %Adjust values with acquired T1 adn T2 values
        T1Estimated_s (1,1) double = 0.30
        T2Estimated_s (1,1) double = 0.015
        TEcho2D_s (1,1) double = 3.0e-3
        %Auto Update the T1 and T2 estimates with the new acquired values.
        AutoUpdateEstimates (1,1) logical = true

        %2D slice in zx plane, y is vertical (based upon Localizer_Y_Height_Flash_2D.m)
        Orientation2D char = 'zx'
        %10 mm FOV - bore diameter 
        %Fov2D_m (1,1) double = 0.010
        %For 5 mm inside 10 mm
        Fov2D_m (1,1) double = 0.014
        %Slice being sampled within the FOV - 5 mm vertical thickness of region being sampled
        SliceThickness_m (1,1) double = 0.005
        SliceOffset_m (1,1) double = 0.000
        %This controls the spatial resolution, a higher value = better spatial resolution
        %But longer acquisition time
        MatrixSize2D (1,1) double = 12
        %For 5 mm inside 10 mm
        %MatrixSize2D (1,1) double = 16
        %Phase Oversamplin x2 to prevent wrap around artifact (standard oversampling from MAGSPEC)
        PhaseOS2D (1,1) double = 2
        %Recover time points /T1 map, increaisng will improve T1 Fit accuracy
        %But will take more time
        %Smaller will decrease acquisiton time
        NT1Points2D (1,1) double = 5
        T1Recovery2D char = 'Auto'
        %From Spin_Echo_T2, raised to avoid background noise
        %RoiRelThreshold (1,1) double = 0.35
        %Lower value to see fainter signal
        RoiRelThreshold (1,1) double = 0.10
        %Using Osensa to meassure temperature
        %Set to true when osensa is being used
        UseOsensa (1,1) logical = false
        OsensaPort string = "COM3"

        %Optional 2D FLASH phase-shift thermometry step after T1 and T2 (adapted from MR_Therm.m)
        UseFlashThermometry (1,1) logical = false
        %FLASH echo time and repetition time in seconds (from MR_Therm.m)
        FlashTE_s (1,1) double = 3.0e-3
        FlashTR_s (1,1) double = 100e-3
        %Standard water PRF thermal coefficient (-0.010 ppm/C, from MR_Therm.m)
        PrfAlpha_per_C (1,1) double = -0.010e-6

        %Simulation of Hardware
        UseDummyDevice (1,1) logical = false
        %How often the magnet freq drift is re-centered [s]
        FreqRecheckInterval_s (1,1) double = 120

        %Folder Path will create folder in Main File
        BaseOutputDir char = ''
        %Folder Path to GDrive
        % BaseOutputDir char = 'G:\My Drive\...'
        RepoRootDir char = ''

        %Path to saved_defaults.json so the last chosen settings are remembered next run
        DefaultsFile char = ''
    end

    methods
        %The following is to create a default preset for water and nanoparticles
        %Before each run the user will be pormpted to use last settings (A summary will be displayed at the start)
        %If settings need to be changed, they can by choosing option 2, the new settings will be saved as the new defaults for next run
        
        function obj = ExperimentConfig(sampleType)
            %Auto-locating magspec-mri root (for LoadSystem.m), output folder, and saved defaults file
            pkgDir           = fileparts(mfilename('fullpath'));
            projectDir       = fileparts(pkgDir);
            obj.RepoRootDir  = fileparts(projectDir);
            obj.DefaultsFile = fullfile(projectDir, 'saved_defaults.json');

            %Loads last saved defaults if saved_defaults.json file exists
            obj = obj.loadDefaults();

            %If G drive path is still commented out, use default local output folder
            if isempty(obj.BaseOutputDir)
                obj.BaseOutputDir = fullfile(projectDir, 'output');
            end

            %If called with no input (normal lab run), show saved defaults and ask 1=continue or 2=change
            %If called with a sample name, skip prompts
            if nargin == 0 || isempty(sampleType)
                obj = obj.promptContinueOrEdit();
            else
                obj = obj.setSample(sampleType);
            end
        end

        %Shows the current saved defaults and lets the user press 1 to run or 2 to edit them
        function obj = promptContinueOrEdit(obj)

            %Reminder to manually shim the magnet once at the start of the day with the oil sample
            fprintf('\n--------------------------------\n');
            fprintf(' REMINDER: If this is the first scan of the day, run manual shim\n');
            fprintf(' ONLY use the 10 mm OIL sample\n');
            fprintf(' Do NOT shim on magnetic nanoparticles.\n');
            fprintf('--------------------------------\n');

            fprintf('\n=======\n');
            fprintf(' Current Saved Defaults\n');

            fprintf('=======\n');

            fprintf('  Sample Info       : ID="%s" | Core=%.1f nm | Shell=%.1f nm | %.2f mg/mL (%.2f mM Fe) | %s\n', ...
                obj.SampleID, obj.Core_nm, obj.Shell_nm, obj.Conc_mg_mL, obj.Conc_Fe_mM, obj.ExpPhase);

            fprintf('  Sample            : %s (Start T1 = %.3f s, T2 = %.3f s)\n', ...
                obj.SampleType, obj.T1Estimated_s, obj.T2Estimated_s);

            fprintf('  Duration          : %.0f s (%.1f min)\n', ...
                obj.TotalDuration_s, obj.TotalDuration_s / 60);

            fprintf('  Acquisition Mode  : %s\n', obj.AcquisitionMode);
            fprintf('  Spatial Mode      : %s\n', obj.SpatialMode);
            fprintf('  T1 Recovery (2D)  : %s\n', obj.T1Recovery2D);
            fprintf('  Auto-Update Est.  : %s\n', string(obj.AutoUpdateEstimates));
            fprintf('  Osensa Probe      : %s (%s)\n', string(obj.UseOsensa), obj.OsensaPort);
            fprintf('  FLASH Thermometry : %s\n', string(obj.UseFlashThermometry));
            fprintf('=======\n');

            fprintf('Continue with these defaults?\n');
            fprintf('  1) Yes - run with these settings\n');
            fprintf('  2) No  - change settings and save as new defaults\n');

            choice = obj.pickOption('Enter 1 or 2', 2, 1);
            if choice == 2
                obj = obj.promptAllSettings();
                obj.saveDefaults();
            end
        end

        %If no default .json file exists, the user will be prompted to choose between water or nanoparticles
        %The user will also be prompted to chose acqusition mode (2D or 0D), and whether to use Osensa probe or not
        %Walks through each setting one-by-one (pressing Enter keeps the current value)
        function obj = promptAllSettings(obj)
            fprintf('\n--- Update Experiment Settings (press Enter to keep current value) ---\n');


            %% 1 Sample type
            fprintf('\nSample Type (current: %s):\n  1) Water (baseline)\n  2) Nanoparticles\n', obj.SampleType);
            c = obj.pickOption('Choose 1 or 2', 2, []);
            if isequal(c, 1)
                obj = obj.setSample('water');
            elseif isequal(c, 2)
                obj = obj.setSample('nanoparticles');
            end


            %% 2 Total duration in seconds
            val = input(sprintf('\n (600s = 10 minutes) \n Total run duration in seconds (current: %.0f): ', obj.TotalDuration_s));
            if ~isempty(val) && isnumeric(val) && isscalar(val) && val > 0
                obj.TotalDuration_s = val;
            end


            %% 3 Acquisition mode (2D vs 0D)
            fprintf('\nAcquisition Mode (current: %s):\n  1) 2D_Fast (2D spatial map)\n  2) 0D_Fast (bulk)\n', obj.AcquisitionMode);
            c = obj.pickOption('Choose 1 or 2', 2, []);
            if isequal(c, 1), obj.AcquisitionMode = '2D_Fast';
            elseif isequal(c, 2), obj.AcquisitionMode = '0D_Fast'; end


            %% 4 Spatial output mode (Slice vs Voxel)
            fprintf('\nSpatial Mode (current: %s):\n  1) slice (1 mean T1 & T2 per cycle)\n  2) voxel (also export every ROI pixel)\n', obj.SpatialMode);
            c = obj.pickOption('Choose 1 or 2', 2, []);
            if isequal(c, 1), obj.SpatialMode = 'slice';
            elseif isequal(c, 2), obj.SpatialMode = 'voxel'; end


            %% 5 2D T1 Recovery mode
            fprintf('\n2D T1 Recovery Mode (current: %s):\n  1) Auto\n  2) Inversion\n  3) Saturation\n', obj.T1Recovery2D);
            c = obj.pickOption('Choose 1, 2, or 3', 3, []);
            if isequal(c, 1), obj.T1Recovery2D = 'Auto';
            elseif isequal(c, 2), obj.T1Recovery2D = 'Inversion';
            elseif isequal(c, 3), obj.T1Recovery2D = 'Saturation'; 
            end


            %% 6 Auto-update T1/T2 estimates
            %Default T1 and T2 estimates are set based on the sample type (water or nanoparticles)
            %Updating the estimates each cycle allows the MRI system to adjust the scan timing as temperature changes
            fprintf('\nAuto-update T1/T2 estimates each cycle? (current: %s):\n  1) Yes (true)\n  2) No  (false)\n', string(obj.AutoUpdateEstimates));
            c = obj.pickOption('Choose 1 or 2', 2, []);
            if isequal(c, 1), obj.AutoUpdateEstimates = true;
            elseif isequal(c, 2), obj.AutoUpdateEstimates = false; end


            %% 7 Osensa temperature probe

            fprintf('\nUse Osensa temperature probe? (current: %s):\n  1) Yes (true)\n  2) No  (false)\n', string(obj.UseOsensa));
            c = obj.pickOption('Choose 1 or 2', 2, []);
            if isequal(c, 1), obj.UseOsensa = true;
            elseif isequal(c, 2), obj.UseOsensa = false; 
            end


            %% 8 2D FLASH phase-shift thermometry

            fprintf('\nUse 2D FLASH MRI phase-shift thermometry? (current: %s):\n  1) Yes (true)\n  2) No  (false)\n', string(obj.UseFlashThermometry));
            c = obj.pickOption('Choose 1 or 2', 2, []);
            if isequal(c, 1), obj.UseFlashThermometry = true;
            elseif isequal(c, 2), obj.UseFlashThermometry = false; end

            %% 9 Optional sample metadata for CSV logging (press Enter to keep current)
            fprintf('\n--- Optional Sample Metadata (press Enter to keep current) ---\n');

            txt = input(sprintf('Sample ID label (current: "%s"): ', obj.SampleID), 's');
            if ~isempty(strtrim(txt)), obj.SampleID = strtrim(txt); end

            txt = input(sprintf('Experiment Phase, e.g. Phase0 / Phase1_Cooling / Phase2_Laser (current: "%s"): ', obj.ExpPhase), 's');
            if ~isempty(strtrim(txt)), obj.ExpPhase = strtrim(txt); end

            val = input(sprintf('Magnetic Core diameter in nm (current: %.2f, enter NaN for water): ', obj.Core_nm));
            if ~isempty(val) && isnumeric(val) && isscalar(val), obj.Core_nm = val; end

            val = input(sprintf('Gold Shell thickness in nm (current: %.2f, enter NaN for water): ', obj.Shell_nm));
            if ~isempty(val) && isnumeric(val) && isscalar(val), obj.Shell_nm = val; end

            val = input(sprintf('Nanoparticle concentration in mg/mL (current: %.3f, enter 0 or NaN for water): ', obj.Conc_mg_mL));
            if ~isempty(val) && isnumeric(val) && isscalar(val), obj.Conc_mg_mL = val; end

            val = input(sprintf('Iron (Fe) concentration in mM (current: %.3f, enter NaN if unknown): ', obj.Conc_Fe_mM));
            if ~isempty(val) && isnumeric(val) && isscalar(val), obj.Conc_Fe_mM = val; end
        end

        %Saves the chosen settings to saved_defaults.json so they become the defaults next run
        function saveDefaults(obj)
                s = struct( ...
                'SampleType',          obj.SampleType, ...
                'SampleID',            obj.SampleID, ...
                'Core_nm',             obj.Core_nm, ...
                'Shell_nm',            obj.Shell_nm, ...
                'Conc_mg_mL',          obj.Conc_mg_mL, ...
                'Conc_Fe_mM',          obj.Conc_Fe_mM, ...
                'ExpPhase',            obj.ExpPhase, ...
                'TotalDuration_s',     obj.TotalDuration_s, ...
                'AcquisitionMode',     obj.AcquisitionMode, ...
                'SpatialMode',         obj.SpatialMode, ...
                'T1Recovery2D',        obj.T1Recovery2D, ...
                'AutoUpdateEstimates', obj.AutoUpdateEstimates, ...
                'UseOsensa',           obj.UseOsensa, ...
                'OsensaPort',          char(obj.OsensaPort), ...
                'UseFlashThermometry', obj.UseFlashThermometry);

            fid = fopen(obj.DefaultsFile, 'w');

            if fid ~= -1
                fprintf(fid, '%s', jsonencode(s, 'PrettyPrint', true));
                fclose(fid);
                fprintf('\nSaved new defaults to: %s\n', obj.DefaultsFile);
            end
        end

        %Loads previously saved settings from saved_defaults.json if the file exists
        %If the file does not exist, the built-in defaults are used
        %If the file exists but cannot be read, a warning is printed and built-in defaults are used
        function obj = loadDefaults(obj)
            if isempty(obj.DefaultsFile) || ~exist(obj.DefaultsFile, 'file')
                return;
            end
            try
                s = jsondecode(fileread(obj.DefaultsFile));
                if isfield(s, 'SampleType'),                                        obj = obj.setSample(s.SampleType); end
                if isfield(s, 'SampleID')   && ~isempty(s.SampleID),     obj.SampleID   = char(s.SampleID); end
                if isfield(s, 'Core_nm')    && ~isempty(s.Core_nm),      obj.Core_nm    = s.Core_nm; end
                if isfield(s, 'Shell_nm')   && ~isempty(s.Shell_nm),     obj.Shell_nm   = s.Shell_nm; end
                if isfield(s, 'Conc_mg_mL') && ~isempty(s.Conc_mg_mL),   obj.Conc_mg_mL = s.Conc_mg_mL; end
                if isfield(s, 'Conc_Fe_mM') && ~isempty(s.Conc_Fe_mM),   obj.Conc_Fe_mM = s.Conc_Fe_mM; end
                if isfield(s, 'ExpPhase')   && ~isempty(s.ExpPhase),     obj.ExpPhase   = char(s.ExpPhase); end
                if isfield(s, 'TotalDuration_s'),               obj.TotalDuration_s     = s.TotalDuration_s; end
                if isfield(s, 'AcquisitionMode'),               obj.AcquisitionMode     = char(s.AcquisitionMode); end
                if isfield(s, 'SpatialMode'),                   obj.SpatialMode         = char(s.SpatialMode); end
                if isfield(s, 'T1Recovery2D'),                  obj.T1Recovery2D        = char(s.T1Recovery2D); end
                if isfield(s, 'AutoUpdateEstimates'),           obj.AutoUpdateEstimates = logical(s.AutoUpdateEstimates); end
                if isfield(s, 'UseOsensa'),                     obj.UseOsensa           = logical(s.UseOsensa); end
                if isfield(s, 'OsensaPort'),                    obj.OsensaPort          = string(s.OsensaPort); end
                if isfield(s, 'UseFlashThermometry'),           obj.UseFlashThermometry = logical(s.UseFlashThermometry); end
            catch ME
                warning('mri_relaxometry:LoadDefaultsFailed', ...
                'Could not load saved defaults (%s). Using built-in defaults.', ME.message);
            end
        end

        %This is where the base T1 and T2 estimate values are selected to be used by the MRI system
        %The user can choose between water or nanoparticles
        function obj = setSample(obj, sampleType)
            %Lets you type out nanoparticles or np
            obj.SampleType = char(sampleType);
            %setting input to lower case, and ignoring space
            switch lower(strtrim(obj.SampleType))
                case 'water'
                    obj.T1Estimated_s = 2.80;
                    obj.T2Estimated_s = 2.00;
                    obj.TEcho2D_s     = 5.0e-3;
                case {'nanoparticles', 'np'}
                    obj.T1Estimated_s = 0.06;
                    obj.T2Estimated_s = 0.010;
                    obj.TEcho2D_s     = 3.0e-3;
                
                %Prompts user again to enter the correct presets
                otherwise
                    error('Unknown sample "%s". Use ''water'' or ''nanoparticles''.', obj.SampleType);
            end
        end

        %Performing a basic check to make sure all values are accurate
        %This is to prevent any errors or typos that can be caught before running the acquistion
        function validate(obj)
            if obj.TotalDuration_s <= 0
                error('TotalDuration_s must be > 0.');
            end
            %Checking if the T1 and T2 values are all postive
            if obj.T1Estimated_s <= 0 || obj.T2Estimated_s <= 0
                error('T1Estimated_s and T2Estimated_s must be > 0.');
            end
            %Making sure correct acuqistion mode is being used
            if ~any(strcmpi(strtrim(obj.AcquisitionMode), {'2d_fast', '0d_fast'}))
                error('Unknown AcquisitionMode "%s". Use ''2D_Fast'' or ''0D_Fast''.', obj.AcquisitionMode);
            end
            if ~any(strcmpi(strtrim(obj.T1Recovery2D), {'auto', 'inversion', 'saturation'}))
                error('T1Recovery2D must be ''Auto'', ''Inversion'', or ''Saturation''.');
            end
            if ~any(strcmpi(strtrim(obj.SpatialMode), {'slice', 'voxel'}))
                error('SpatialMode must be ''slice'' or ''voxel''.');
            end
        end
        
        %A summary of all presets that will be used for the acuqistion
        %This will be printed before the actual acquistion begins
        %Also makes it easy to know what data was collected using which presets
        function printSummary(obj, csvPath)
            fprintf('========\n');
            fprintf(' Sequential T1 & T2 Acquisition\n');
            fprintf(' Sample            : %s (Start T1 = %.3f s, T2 = %.3f s)\n', ...
                obj.SampleType, obj.T1Estimated_s, obj.T2Estimated_s);

            fprintf(' Mode              : %s (Auto-update estimates: %s)\n', ...
                obj.AcquisitionMode, string(obj.AutoUpdateEstimates));

            fprintf(' Spatial Mode      : %s\n', obj.SpatialMode);
            fprintf(' Duration          : %.1f s (%.2f min)\n', ...
                obj.TotalDuration_s, obj.TotalDuration_s / 60);

            fprintf(' Osensa Probe      : %s\n', string(obj.UseOsensa));
            fprintf(' FLASH Thermometry : %s\n', string(obj.UseFlashThermometry));

            fprintf(' CSV Output Folder : %s\n', csvPath);
            fprintf('=======\n');
        end
    end

    %The following is used to keep prompting the user
    %This to prevent typos or invalid inputs from being entered and user from having to restart the entire program
    methods (Access = private)
        %Keeps prompting until the user enters one valid choise (macChoice) or hits Enter to keep defaultVal
        function choice = pickOption(~, promptText, maxChoice, defaultVal)
            while true
                raw = input([promptText ': ']);
                if isempty(raw)
                    choice = defaultVal;
                    return;
                end
                if isnumeric(raw) && isscalar(raw) && any(raw == 1:maxChoice)
                    choice = raw;
                    return;
                end
                fprintf('Invalid choice. Please enter a number from 1 to %d.\n', maxChoice);
            end
        end
    end
end