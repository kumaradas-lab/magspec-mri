%This code analyses the data that is collected 

classdef RelaxationAnalyzer

    methods (Static)
        
        %The purpose of this section is to isolate the data that is relevant to the sample
        %The rest of the empty test tube will be ignored
        function roiMask = buildCapillarySafeROI(refMag, relThresh)
            refMag = double(refMag);
            maxVal = max(refMag(:));

            %If the image that is all 0 or NaN, it will return an all true mask
            %preventing things from crashing but also creating the zone that will be ignored
            if ~isfinite(maxVal) || maxVal <= 0
                roiMask = true(size(refMag));
                return;
            end

            % Use 99.5th percentile so a single hot pixel doesn't skew threshold
            sortedVals = sort(refMag(:));
            refPeak = sortedVals(max(1, round(0.995 * numel(sortedVals))));
            if refPeak <= 0
                refPeak = maxVal;
            end

            %Marks every pixel that is at least 35% bright as refpeak = true
            %In other terms defining a minimum threshold
            rawMask = refMag >= (relThresh * refPeak);

            %Mild 3x3 neighbor check for 5.0 mm OD (4.14 mm ID) tubes; 
            %Falls back to raw pixels if narrow
            neighborCount = conv2(double(rawMask), ones(3, 3), 'same');
            %If neighboring pixels are bright theen isolated noise dots are removed for wider tube
            smoothMask = rawMask & (neighborCount >= 4);

            %If the test tube is small then use rawMask
            if nnz(smoothMask) >= 3
                roiMask = smoothMask;
            elseif nnz(rawMask) >= 1
                roiMask = rawMask;
            
            %If rawMask is empty, then pick the single brightest pixel
            else
                [~, idxMax] = max(refMag(:));
                roiMask = false(size(refMag));
                roiMask(idxMax) = true;
            end
        end



        %The following is used to create the fit ofr T1 and T2
        %The code is adapted from the Example_Spin_Echo_T1.m and Example_Spin_Echo_T2.m
        %The magspec fitter is also used (StandardFunctions/pdFunctions/fit_exp.m)

        function res = fit2DRelaxationMap(imgStack, dataTime, roiMask, isT1, tauEst)
            %Creating empty array (tauMap, roiIdx, tauVals, M0Vals)
            %This also allows the background pixels to stay NaN (basically blank on the 2D map)
            [nR, nP, nT] = size(imgStack);
            tauMap = nan(nR, nP);

            %We already calculate M0 for each ROI pixel, so we create a 2D map to store them
            %This lets us export voxel-by-voxel signal intensities and compute contrast later
            M0Map  = nan(nR, nP);            
            roiIdx = find(roiMask);

            tauVals = nan(numel(roiIdx), 1);
            M0Vals  = nan(numel(roiIdx), 1);
            
            %Stores goodness-of-fit R^2 (0 to 1) for each ROI pixel
            r2Vals  = nan(numel(roiIdx), 1);

            %Passing to MagSpec's fit_exp.m
            fitSettings = struct();
            %Disabling popup (Prevents a popup for every pixel)
            fitSettings.hParent          = 0;
            %This is for T1 Recovery using the forumla (M_0 + A * exp(-t/T_1)
            %False for T2
            fitSettings.EndOffset        = isT1;
            %Single exp fit only
            fitSettings.DoubleExp        = false;

            %Matlabs fminsearch nonlinear least-squares
            fitSettings.SingleExpFitType = 0; 
            %Stopping sliding-average smoothing betweem 1 point and another
            fitSettings.RingFilter       = 0;

            %Accepts fits between x0.02 and x50 estimate
            %Want something thats wide so real change is not biased
            %And small enough to avoid broken/ negative fits from noisy edge pixels
            minPlausibleTau = max(1e-4, tauEst * 0.02);
            maxPlausibleTau = max(30.0, tauEst * 50.0);

            flatStack = reshape(imgStack, nR * nP, nT);

            %Loop for pixels, flattens 3D stack to pixel x time, extract pixel k curve y
            %Runs fit_exp, save T.tau and M0
            for k = 1:numel(roiIdx)
                y = double(flatStack(roiIdx(k), :));
                try
                    T = fit_exp(y, double(dataTime), fitSettings);
                    if isfinite(T.tau) && T.tau >= minPlausibleTau && T.tau <= maxPlausibleTau
                        tauVals(k) = T.tau;
                        M0Vals(k)  = mri_relaxometry.RelaxationAnalyzer.extractM0(T, isT1);
                        r2Vals(k)  = mri_relaxometry.RelaxationAnalyzer.computeFitR2(T);
                    end
                catch
                end
            end

            tauMap(roiIdx) = tauVals;
            %Places each pixel's fitted M0 intensity into its matching spot on the 2D map
            M0Map(roiIdx)  = M0Vals;
            valid = isfinite(tauVals);

            %Mean + SNR fall back, averages all valid ROI pixels (mean, std)
            %But if individual pixel are too noisy to fit, the raw ROI signal is averaged across
            %Pixels first (meanCurve) to boost SNR, and then the fits that single averagaed curve are used
            if any(valid)
                tauMean = mean(tauVals(valid));
                tauStd  = std(tauVals(valid));
                M0Mean  = mean(M0Vals(valid), 'omitnan');
                r2Mean  = mean(r2Vals(valid), 'omitnan');
            else
                %Low-SNR fallback: fit spatially averaged ROI curve
                meanCurve = mean(double(flatStack(roiIdx, :)), 1);
                tauMean = NaN;
                M0Mean  = NaN;
                tauStd  = NaN;
                r2Mean  = NaN;
                try
                    T = fit_exp(meanCurve, double(dataTime), fitSettings);
                    if isfinite(T.tau) && T.tau > 0
                        tauMean = T.tau;
                        M0Mean  = mri_relaxometry.RelaxationAnalyzer.extractM0(T, isT1);
                        r2Mean  = mri_relaxometry.RelaxationAnalyzer.computeFitR2(T);
                    end
                catch
                end
            end

            %The final output, all of the values are put into one neat struct
            res = struct( ...
                'tau_s',     tauMean, ...
                'tau_std_s', tauStd, ...
                'R2_fit',    r2Mean, ...
                'M0',        M0Mean, ...
                'map_s',     tauMap, ...
                'M0_map',    M0Map, ...
                'roiMask',   roiMask);
        end


        %In MagSpec Turbo Spin Echo (sequence_Spin_Echo.m) the total k space lines n
        %Need to divide evenly by the TurboFactor
        function d = largestDivisorAtMost(n, limitVal)
            %Checking all integers to 1
            limitVal = max(1, floor(limitVal));
            candidates = 1:min(n, limitVal);
            %Keeping only exact divisors
            divisors = candidates(mod(n, candidates) == 0);
            
            %The largest exact divisor is selected
            if isempty(divisors)
                d = 1;
            else
                d = divisors(end);
            end
        end

        %Calculates goodness-of-fit R^2 (0 to 1) from MagSpec's fit_exp output struct T
        %Helps catch noisy or failed T1/T2 fits later (close to 1 = clean exponential fit)
        function r2 = computeFitR2(T)
            r2 = NaN;
            if ~isstruct(T) || ~isfield(T, 'xminSingle') || numel(T.xminSingle) < 3
                return;
            end
            if ~isfield(T, 'dataPhaseCorrectedReal') || ~isfield(T, 'timeCorrected')
                return;
            end

            y = double(T.dataPhaseCorrectedReal(:));
            t = double(T.timeCorrected(:));

            %Skips any early echoes that fit_exp was told to ignore
            if isfield(T, 'fitExpSettings') && isfield(T.fitExpSettings, 'omitFirstnEchoes')
                nOmit = T.fitExpSettings.omitFirstnEchoes;
                if nOmit > 0 && numel(y) > nOmit + 2
                    y = y(nOmit+1:end);
                    t = t(nOmit+1:end);
                end
            end

            if numel(y) ~= numel(t) || numel(y) < 3
                return;
            end

            %Evaluates the fitted curve yFit = offset + A * exp(-t / tau) from fit_exp.m
            yFit  = T.xminSingle(1) + T.xminSingle(2) * exp(-t / T.xminSingle(3));
            ssRes = sum((y - yFit).^2);
            ssTot = sum((y - mean(y)).^2);
            if ssTot > 0 && isfinite(ssRes)
                r2 = 1 - (ssRes / ssTot);
            end
        end
    end


    %Reading the output from MagSpec's fit_exp.m output array T.xminSingle
    methods (Static, Access = private)

        %Extract the equilibrium signal intensity M_0 from MagSpec's T.xminSingle = [offset, amplitude, tau]
        function m0 = extractM0(T, isT1)
            m0 = NaN;
            if ~isstruct(T) || ~isfield(T, 'xminSingle')
                return;
            end
            
            % For T1 - (isT1 = true)
            % y(t) = M_0 + A * exp(-t/T_1), M_0 is T.xminSingle(1) in other terms the steady-state offset
            if isT1 && ~isempty(T.xminSingle)
                m0 = T.xminSingle(1);
            
            % For T2 - (isT1 = false)
            % y(t) = 0 + A * exp(-t/T_2), M_0 is T.xminSingle(2) in other terms the initial amplitude at t=0
            elseif ~isT1 && numel(T.xminSingle) >= 2
                m0 = T.xminSingle(2);
            end
        end
    end
end