%This code looks over the live hardware connections
%Loads the MagSpec MRI system, tracks the Larmor Frequency drift
%It also established connectin with the Osesnsa Temperature probe


classdef MagSpecHardware < handle

    %Assigning these before calling for Loadsystem.m
    %So they can be populated by loadsystem.m
    properties
        HW = []
        MySave = []
        OsensaDev = []
        UseOsensa (1,1) logical = false
    end


    methods
        function obj = MagSpecHardware(cfg)
            obj.UseOsensa = cfg.UseOsensa;

            %Adds magspec-mri root folder to MATLAB path fisrst (for
            %enable_osensa.m and LoadSystem.m
            if ~isempty(cfg.RepoRootDir) && exist(fullfile(cfg.RepoRootDir, 'LoadSystem.m'), 'file')
                addpath(cfg.RepoRootDir, '-begin');
            end

            %Establishing a connection with Osensa Temperature Probe
            %This is taken from enable_Osensa.m
            if obj.UseOsensa
                %Adds magspec-MRI root to Python's sys.path so Python can
                %find the osensaMatlab folder
                if ~isempty(cfg.RepoRootDir) && exist(fullfile(cfg.RepoRootDir, 'osensaMatlab'), 'dir')
                    if count(py.sys.path, cfg.RepoRootDir) == 0
                        insert(py.sys.path, int32(0), cfg.RepoRootDir);
                    end
                end
                fprintf('Connecting to Osensa sensor on %s...\n', cfg.OsensaPort);
                obj.OsensaDev = enable_osensa(cfg.OsensaPort);
            end

            %Establsihing connection with the MRI System, using loadsystem.m
            fprintf('Loading MagSpec MRI system...\n');
            if ~isempty(cfg.RepoRootDir) && exist(fullfile(cfg.RepoRootDir, 'LoadSystem.m'), 'file')
                addpath(cfg.RepoRootDir, '-begin');
            end

            HW = [];
            mySave = [];
            %The following snippet is taken from Loadsystem.m
            if cfg.UseDummyDevice
                LoadSystem('dummy');
            else
                LoadSystem();
            end
            obj.HW = HW;
            obj.MySave = mySave;

            %Finding the Larmor Frequency, this is taken from Magspec code file (Find_Frequency_Sweep.m)
            %Once the Lamor Frequency is found, its saved
            obj.HW.FindFrequencyPause = min(max(1.0, cfg.T1Estimated_s * 2), 6.0);
            obj.HW.FindFrequencySweep.maxTime = cfg.FreqRecheckInterval_s;

            %This forces a frequency sweep to be performed everytime the code is ran
            obj.sweepFrequency(0);
            fprintf('Initial Larmor frequency: %.6f MHz\n\n', obj.HW.fLarmor / 1e6);
        end

        %The Larmor Freq is found again after 120 s
        function sweepFrequency(obj, minInterval_s)
            [obj.HW, obj.MySave] = Find_Frequency_Sweep(obj.HW, obj.MySave, minInterval_s);
        end

        %Reads Osensa Temperature in Celius 
        %The code is mostly taken from the file
        function temp_C = readTemperature(obj, cycleIdx)
            temp_C = NaN;
            if ~obj.UseOsensa || isempty(obj.OsensaDev)
                return;
            end
            try
                temp_C = double(obj.OsensaDev.read_channel_temp());

            %Ignored any errors if the COM port is closed
            catch ME
                warning('Osensa read failed on cycle %d: %s', cycleIdx, ME.message);
            end
        end

        %If the connection is lost and error message is returned
        function closeOsensa(obj)
            if ~isempty(obj.OsensaDev)
                try
                    obj.OsensaDev.close();
                    disp('Osensa Transmitter OFF');
                catch
                end
                obj.OsensaDev = [];
            end
        end
        %Safely disconnecting from Osensa
        function delete(obj)
            obj.closeOsensa();
        end
    end
end