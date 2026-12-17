%% Gradient Echo 2D (Flash 2D) - Live Vertical Y Height Localizer
% This example acquires a 2D gradient echo image with Ernst angle excitation.
% 2d-image parallel to the y-axis of the magnet coordinate system that can be
% used to localize the height of a sample in the magnet.
%
% Adapted from MagSpec's Localizer_Y_Height_Flash_2D.m
% Modified by: Mohit Singh Aulakh
% Runs in a continuous live-updating loop so you can slide a 1 cm water column
% in a 5 mm tube up/down in the bore and center it right at Y = 0 in real time.

% Current Frame Rate set 1 every 10 s.  
% To Increase Fram Rate (the following settings will increase fram rate to
% 2.5 s per frame)
% Set Seq.AQSlice(1).PhaseOS(2) = 1; or Resolution = 0.5e-3

% Added a right-side grayscale colorbar (MRI Signal Amplitude in nT) and
% a Water vs. Nanoparticle preset so short-T1/short-T2* nanoparticles show up clearer.
% Stop anytime by closing Figure 11, clicking the Stop button, or pressing any key.

%%
LoadSystem;                                         % load system parameters (reset to default: HW Seq AQ TX Grad)

%Ask which sample is in the bore so we pick the right T1, TE, and resolution
fprintf('\nSelect sample for Live Y-Height Localizer:\n');
fprintf('  1) Water         (T1 = 2600 ms, TE = 9 ms, 0.25 mm res, 1 avg)\n');
fprintf('  2) Nanoparticles (T1 = 50 ms,   TE = 3 ms, 0.50 mm res, 2 avg)\n');
sampleChoice = input('Choose 1 or 2 [default 1]: ');
if isempty(sampleChoice) || ~ismember(sampleChoice, [1, 2])
  sampleChoice = 1;
end

%Run one Larmor frequency sweep up front before entering the live loop
%Reject noisy sweeps (SD > 50 Hz) so a weak NP sample or empty tube keeps the last good water/oil fLarmor
HW.FindFrequencySweep.fOffsetFIDsStdMaxValue = 50;
[HW, mySave] = Find_Frequency_Sweep(HW, mySave, 0);
fprintf('Live localizer locked at fLarmor = %.6f MHz\n', HW.fLarmor / 1e6);

%Lock Larmor frequency inside the live loop so lifting an empty/partial tube won't lock onto noise
Seq.Find_Frequency_interval = Inf;

if sampleChoice == 2
  %Ask for either a single T1 value (e.g. 50) or a [min max] range in ms (e.g. [30 300])
  %Uses the geometric mean so one Ernst flip angle stays near-optimal across the whole T1 range
  t1Input = input('Enter expected NP T1 in ms (single value or [min max], Enter for [50 300]): ');
  if isempty(t1Input) || ~isnumeric(t1Input) || any(t1Input <= 0)
    t1Input = [50, 300];
  end
  t1Center_ms = sqrt(min(t1Input) * max(t1Input));

  %Nanoparticle preset: short TE (3 ms) to beat fast T2* decay,
  %slightly coarser 0.5 mm pixels (4x SNR) + 2 averages (~3.8 s/frame)
  sampleLabel = sprintf('NP (T1=%.0fms)', t1Center_ms);
  Seq.Loops = 2;                                    % number of loop averages 1...
  Seq.T1 = t1Center_ms * 1e-3;                      % T1 of sample; excitation angle is acos(exp(-Seq.tRep/Seq.T1))/pi*180
  Seq.tEcho = 3e-3;                                 % echo time in seconds e.g. 4e-3
  Seq.tRep = 15e-3;                                 % repetition time in seconds (default is Seq.tEcho*2)

  ernstDeg = acosd(exp(-Seq.tRep / Seq.T1));
  fprintf('Using T1 = %.1f ms (from range [%.0f, %.0f] ms) -> Ernst flip angle = %.1f deg\n', ...
    t1Center_ms, min(t1Input), max(t1Input), ernstDeg);
  % % Pixels and size %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  Seq.AQSlice(1).Resolution = 0.50e-3;
  % Seq.AQSlice(1).nRead = 16;                        % number of pixels in read direction
  % Seq.AQSlice(1).nPhase(2) = 16;                    % number of pixels in phase direction
  Seq.AQSlice(1).HzPerPixMin = 1000;                % bandwidth per pixel in Hz (1/HzPerPixMin = duration of AQ window, 0: longest possible)
  Seq.AQSlice(1).sizeRead = 0.016;                  % size in read direction in meter
  Seq.AQSlice(1).sizePhase(1) = Inf;                % size in phase(1) direction in meter
  Seq.AQSlice(1).sizePhase(2) = 0.032;              % size in phase(2) direction in meter
  Seq.AQSlice(1).sizePhase(3) = Inf;                % size in phase(3) direction in meter
  Seq.AQSlice(1).thickness = 0.005+Inf;             % slice thickness in meter
  %Fast hard RF pulse works cleanly with thickness = Inf and allows short 3 ms TE
  Seq.AQSlice(1).excitationPulse = @Pulse_Rect;     % excitation pulse function (type "Pulse_" than press tab for selection of pulses)

  % % Oversampling %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  Seq.AQSlice(1).PhaseOS(2) = 2;                    % oversampling phase(2)  1...
else
  %Water preset: matches the original high-res Localizer_Y_Height_Flash_2D settings (with water T1 = 2600 ms)
  sampleLabel = 'Water';
  Seq.Loops = 1;                                    % number of loop averages 1...
  Seq.T1 = 2600e-3;                                 % T1 of sample; excitation angle is acos(exp(-Seq.tRep/Seq.T1))/pi*180
  Seq.tEcho = 9e-3;                                 % echo time in seconds e.g. 4e-3
  Seq.tRep = 20e-3;                                 % repetition time in seconds (default is Seq.tEcho*2)

  % % Pixels and size %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  Seq.AQSlice(1).Resolution = 0.25e-3;
  % Seq.AQSlice(1).nRead = 16;                        % number of pixels in read direction
  % Seq.AQSlice(1).nPhase(2) = 16;                    % number of pixels in phase direction
  Seq.AQSlice(1).HzPerPixMin = 0;                   % bandwidth per pixel in Hz (1/HzPerPixMin = duration of AQ window, 0: longest possible)
  Seq.AQSlice(1).sizeRead = 0.016;                  % size in read direction in meter
  Seq.AQSlice(1).sizePhase(1) = Inf;                % size in phase(1) direction in meter
  Seq.AQSlice(1).sizePhase(2) = 0.032;              % size in phase(2) direction in meter
  Seq.AQSlice(1).sizePhase(3) = Inf;                % size in phase(3) direction in meter
  Seq.AQSlice(1).thickness = 0.005+Inf;             % slice thickness in meter
  Seq.AQSlice(1).excitationPulse = @Pulse_Sinc_3_Hamming;  % excitation pulse function (type "Pulse_" than press tab for selection of pulses)

  % % Oversampling %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  Seq.AQSlice(1).PhaseOS(2) = 4;                    % oversampling phase(2)  1...
end

% % Orientation in space %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Seq.AQSlice = get_AlphaPhiTheta(Seq.AQSlice, 'yx');  % imaging encoding directions (slice/phase(1), phase(2), read/phase(3))
% Seq.AQSlice = get_AlphaPhiTheta(Seq.AQSlice, 'yz');  % imaging encoding directions (slice/phase(1), phase(2), read/phase(3))

% % Plot %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Turn off sequence timing plots and per-loop plots so the live loop runs faster
Seq.plotSeqAQ = [];                                 % plot sequence on real timeline, plots RF, AQ and Grad (1==x, 2==y, 3==z, 0 no gradient)
Seq.LoopPlot = 0;                                   % plot every loop

Seq.AQSlice(1).plotkSpace = 0;                      % plot k-space
%Keep plotImage off inside sequence_Flash so we only plot once per frame below (no double-plotting/flicker)
Seq.AQSlice(1).plotImage = 0;                       % plot image
Seq.AQSlice(1).plotImageHandle = 11;
Seq.AQSlice(1).plotPhase = 0;                       % plot phase of k-space and/or image
Seq.AQSlice(1).raiseFigures = false;                % stops Figure 11 from stealing focus every frame
%Scale grayscale signal amplitude to nanotesla (nT) so the right-side colorbar numbers are easy to read
Seq.AQSlice(1).AmplitudeUnit = 'nT';
Seq.AQSlice(1).AmplitudeUnitScale = 1e-9;
Seq.AQSlice(1).ZeroFillWindowSize = 1.4;            % zero fill window size (high k-space values are damped by a cos^2 law)
Seq.AQSlice(1).ZeroFillFactor = 4;                  % zero fill resolution factor

if sampleChoice == 2
  %Use longer, gentler dephase/spoiler pulses so short 3 ms TE stays well under the MagSpec gradient limit
  Seq.AQSlice(1).DephaseLengthFactor = 1;           % length factor for the dephase gradient block
  Seq.AQSlice(1).SpoilLengthFactor = 1;             % length factor for the spoiler/crusher gradient block
  Seq.AQSlice(1).sizePhaseSpoil = [1,1,1]*0.5e-3;
else
  Seq.AQSlice(1).DephaseLengthFactor = 0.3;         % length factor for the dephase gradient block
  Seq.AQSlice(1).SpoilLengthFactor = 0.4;           % length factor for the spoiler/crusher gradient block
  Seq.AQSlice(1).sizePhaseSpoil = [1,1,1]*0.2e-3;
end

Seq.CorrectSliceRephase = 0;                        % correct SliceGradTimeIntegralOffset
Seq.CorrectReadRephase = 0;                         % correct ReadGradTimeIntegralOffset
Seq.CorrectPhase = 0;                               % correct frequency drift

Seq.WeightingExponent = 1;                          % weighting exponent: 0 -> RoI weighting, 1 -> AMP.*RoI Weighting, 2 -> AMP.^2.*RoI weighting

%% Set up live Figure 11 with a Stop toggle button and keypress stop
%Create Figure 11 once before the loop; putting the image inside a uipanel keeps
%MagSpec's plot_kSpaceAndImage from deleting our Stop button on each update
hFig = figure(11);
clf(hFig);
set(hFig, 'Name', sprintf('Live Y-Height Localizer [%s] (Close, Click Stop, or Press Any Key)', sampleLabel), ...
    'NumberTitle', 'on');
setappdata(hFig, 'stopRequested', false);

hImgPanel = uipanel('Parent', hFig, ...
    'Units', 'normalized', ...
    'Position', [0, 0.08, 1, 0.92], ...
    'BorderType', 'none');

hStopBtn = uicontrol('Parent', hFig, ...
    'Style', 'togglebutton', ...
    'String', 'Stop Live Localizer', ...
    'Units', 'normalized', ...
    'Position', [0.30, 0.01, 0.40, 0.06], ...
    'FontSize', 10, ...
    'FontWeight', 'bold', ...
    'Value', 0, ...
    'Callback', @(src, ~) set(src, 'String', 'Stopping after current frame...'));

%Pressing any key while Figure 11 is selected also sets the stop flag cleanly
set(hFig, 'KeyPressFcn', @(src, ~) setappdata(src, 'stopRequested', true));
drawnow;

fprintf('Live Y-height localizer running (%s preset)...\n', sampleLabel);
fprintf('Close Figure 11, click "Stop Live Localizer", or press any key in Figure 11 to stop.\n\n');

%% Continuous live acquisition and plot loop
frameNum = 0;

while ishghandle(hFig) && get(hStopBtn, 'Value') == 0 && ~isequal(getappdata(hFig, 'stopRequested'), true)
  frameNum = frameNum + 1;

  %Acquire one 2D FLASH frame (Larmor frequency stays locked via Seq.Find_Frequency_interval = Inf)
  [SeqLoop, mySave] = sequence_Flash(HW, Seq, AQ, TX, Grad, mySave);

  %Flush any Stop button click, key press, or window close that happened during the scan
  drawnow;
  if ~ishghandle(hFig) || get(hStopBtn, 'Value') == 1 || isequal(getappdata(hFig, 'stopRequested'), true)
    break;
  end

  %Clear only the image panel (leaving the Stop button untouched) and plot the new frame
  delete(allchild(hImgPanel));
  SeqLoop.AQSlice(1).plotImage       = 1;
  SeqLoop.AQSlice(1).plotImageHandle = hImgPanel;
  SeqLoop.AQSlice(1).raiseFigures    = false;
  [SeqLoop.data, SeqLoop.AQSlice] = plot_kSpaceAndImage(SeqLoop.data, SeqLoop.AQSlice(1));

  if ishghandle(SeqLoop.AQSlice(1).plotImage) || ...
      (isnumeric(SeqLoop.AQSlice(1).plotImage) && SeqLoop.AQSlice(1).plotImage ~= 0)
    hAx = SeqLoop.AQSlice(1).plotImagehAxes{2};

    %Add a grayscale colorbar on the right showing MRI signal amplitude and its units (nT)
    %Makes it easy to tell real sample signal (high nT) from auto-scaled background noise (low nT)
    hCb = colorbar(hAx, 'eastoutside');
    hCb.Label.String   = sprintf('MRI Signal Amplitude (%s)', SeqLoop.AQSlice(1).AmplitudeUnit);
    hCb.Label.FontSize = 10;

    hold(hAx, 'on');
    plot(hAx, [-5;5], [-15;-15], '-m');
    plot(hAx, [-5;5], [-10;-10], '-m');
    plot(hAx, [-5;5], [-5;-5], '-m');
    plot(hAx, [-5;5], [0;0], '-m');
    plot(hAx, [-5;5], [5;5], '-m');
    plot(hAx, [-5;5], [10;10], '-m');
    plot(hAx, [-5;5], [15;15], '-m');
    plot(hAx, [-5;-5] ,[-15;15], '-m');
    plot(hAx, [0;0], [-15;15], '-m');
    plot(hAx, [5;5], [-15;15], '-m');
    grid(hAx, 'on')
    set(hAx, 'Layer', 'top', ...
      'GridColor', 'm', 'GridAlpha', 0.5, 'GridLineStyle', '--', ...
      'XMinorGrid', 'on', 'YMinorGrid', 'on', 'MinorGridColor', 'm', 'MinorGridAlpha', 0.5);

    % get center of area(s) with high intensity
    w = abs(squeeze(SeqLoop.data.ImageZ)).^SeqLoop.WeightingExponent.*SeqLoop.data.RoI;
    wRead = bsxfun(@times, w, reshape(SeqLoop.data.Ticks(1).ReadZ, [], 1));
    wPhase = bsxfun(@times, w, reshape(SeqLoop.data.Ticks(2).PhaseZ, 1, []));
    readMean = mean(wRead(:), 'omitnan') / mean(w(:), 'omitnan');
    phase2Mean = mean(wPhase(:), 'omitnan') / mean(w(:), 'omitnan');

    LUS = SeqLoop.AQSlice(1).LengthUnitScale;
    LU = SeqLoop.AQSlice(1).LengthUnit;

    %Only draw the magenta center circle if a valid sample signal was found
    if isfinite(readMean) && isfinite(phase2Mean)
      plot(hAx, readMean/LUS, phase2Mean/LUS, 'om', ...
        'LineWidth', 2, 'MarkerSize', 8);
      title(hAx, ...
        sprintf('%s | Frame %d | %c%s = %.3f %s, %c%s = %.3f %s', ...
        sampleLabel, frameNum, ...
        char(916), SeqLoop.AQSlice(1).PhaseCartesianAxis{2}, phase2Mean/LUS, LU, ...
        char(916), SeqLoop.AQSlice(1).ReadCartesianAxis{1}, readMean/LUS, LU));
    else
      title(hAx, sprintf('%s | Frame %d | No sample detected', sampleLabel, frameNum));
    end
    hold(hAx, 'off');
  end

  %Force MATLAB to redraw Figure 11 right away before starting the next frame
  drawnow;
end

%Update button text if Figure 11 is still open so it's clear the live loop stopped
if ishghandle(hFig) && ishghandle(hStopBtn)
  set(hStopBtn, 'String', 'Stopped', 'Enable', 'off');
  drawnow;
end
fprintf('Live Y-height localizer stopped after %d frame(s).\n', frameNum);

%% -----------------------------------------------------------------------------
% (C) Copyright 2024-2025 Pure Devices GmbH, Wuerzburg, Germany
% www.pure-devices.com
%-------------------------------------------------------------------------------