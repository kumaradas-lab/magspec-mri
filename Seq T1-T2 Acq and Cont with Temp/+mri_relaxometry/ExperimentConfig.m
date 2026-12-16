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
        T2Estimated_s (1,1) double = 0.06
        TEcho2D_s (1,1) double = 3.0e-3
        %Auto Update the T1 and T2 estimates with the new acquired values.
        AutoUpdateEstimates (1,1) logical = true

        %2D slice in zx plane, y is vertical (based upon Localizer_Y_Height_Flash_2D.m)
        Orientation2D char = 'zx'
        %10 mm FOV - bore diameter 
        Fov2D_m (1,1) double = 0.010
        %Slice being sampled within the FOV - 5 mm vertical thickness of region being sampled
        SliceThickness_m (1,1) double = 0.005
        SliceOffset_m (1,1) double = 0.000
        %This controls the spatial resolution, a higher value = better spatial resolution
        %But longer acquisition time
        MatrixSize2D (1,1) double = 12
        %Phase Oversamplin x2 to prevent wrap around artifact (standard oversampling from MAGSPEC)
        PhaseOS2D (1,1) double = 2
        %Recover time points /T1 map, increaisng will improve T1 Fit accuracy
        %But will take more time
        %Smaller will decrease acquisiton time
        NT1Points2D (1,1) double = 5
        T1Recovery2D char = 'Auto'
        %From Spin_Echo_T2, raised to avoid background noise
        RoiRelThreshold (1,1) double = 0.35

        %Using Osensa to meassure temperature
        %Set to true when osensa is being used
        UseOsensa (1,1) logical = false
        OsensaPort string = "COM3"

        %Simulation of Hardware
        UseDummyDevice (1,1) logical = false
        %How often the magnet freq drift is re-centered [s]
        FreqRecheckInterval_s (1,1) double = 120

        %Folder Path will create folder in Main File
        BaseOutputDir char = ''
        %Folder Path to GDrive
        % BaseOutputDir char = 'G:\My Drive\...'
        RepoRootDir char = ''
    end

    methods
        function obj = ExperimentConfig(sampleType)
            %Asking for name of file, if not provided
            if nargin == 0 || isempty(sampleType)
                obj = obj.promptForSample();
                obj = obj.promptForSpatialMode();
            else
                obj = obj.setSample(sampleType);
            end

            %Auto-locating magspec-mri root (for LoadSystem.m) and default output folder
            pkgDir          = fileparts(mfilename('fullpath'));
            projectDir      = fileparts(pkgDir);
            obj.RepoRootDir = fileparts(projectDir);
            %If G drive path is uncommented then a default output folder is used
            if isempty(obj.BaseOutputDir)
                obj.BaseOutputDir = fullfile(projectDir, 'output');
            end
        end
        
        %The following is to simply make it easy for data collection
        %Select what is being sampled, water (which acts as the baseline) or the Nanoparticles
        function obj = promptForSample(obj)
            fprintf('\nSelect sample Type:\n');
            fprintf('  1) Water (baseline)\n');
            fprintf('  2) Nanoparticles\n');

            while true
                choice = input('Enter 1 or 2: ');
                if isequal(choice, 1)
                    obj = obj.setSample('water');
                    break;
                elseif isequal(choice, 2)
                    obj = obj.setSample('nanoparticles');
                    break;
                else
                    fprintf('Invalid choice. Please enter 1 or 2.\n');
                end
            end
        end

        %Lets the user pick slice-averaged or voxel-by-voxel data export at startup
        function obj = promptForSpatialMode(obj)
            fprintf('\nSelect spatial output mode:\n');
            fprintf('  1) Slice average (1 mean T1 & T2 per cycle)\n');
            fprintf('  2) Voxel-by-voxel (saves every ROI pixel''s T1, T2, and M0)\n');

            while true
                choice = input('Enter 1 or 2: ');
                if isequal(choice, 1)
                    obj.SpatialMode = 'slice';
                    break;
                elseif isequal(choice, 2)
                    obj.SpatialMode = 'voxel';
                    break;
                else
                    fprintf('Invalid choice. Please enter 1 or 2.\n');
                end
            end
        end

        %This is where the base T1 and T2 estimate values are selected to be used by the MRI system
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
                    obj.T1Estimated_s = 0.30;
                    obj.T2Estimated_s = 0.06;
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
            fprintf(' CSV Output Folder : %s\n', csvPath);
            fprintf('=======\n');
        end
    end
end