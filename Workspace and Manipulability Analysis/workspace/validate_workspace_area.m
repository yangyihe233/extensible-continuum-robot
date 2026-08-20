function results = validate_workspace_area(csvExt, csvFix)

    csvExt = 'pointcloud_xz_slice_points_45-150.csv';
    csvFix = 'pointcloud_xz_slice_points_GR.csv';

    rng(2026);

    shrink0 = 0.85;
    numTrials = 30;

    Nlist = [1000, 2000, 5000, 10000, ...
             20000, 40000, 50000];

    T_ext = readtable(csvExt);
    T_fix = readtable(csvFix);

    [xExt, zExt] = cleanXZ(T_ext);
    [xFix, zFix] = cleanXZ(T_fix);

    nExt = numel(xExt);
    nFix = numel(xFix);

    Nmax = min(nExt, nFix);
    Nlist = Nlist(Nlist <= Nmax);

    % Full-sample estimates.
    AExtFull = boundaryArea(xExt, zExt, shrink0);
    AFixFull = boundaryArea(xFix, zFix, shrink0);

    GFull = ...
        (AExtFull - AFixFull) / AFixFull * 100;

    fprintf('\nFull-sample estimates:\n');
    fprintf('Extensible: %.3f mm^2 = %.3f cm^2\n', ...
        AExtFull, AExtFull/100);
    fprintf('Fixed:      %.3f mm^2 = %.3f cm^2\n', ...
        AFixFull, AFixFull/100);
    fprintf('Area gain:  %.3f %%\n\n', GFull);

    numN = numel(Nlist);

    areaExt = zeros(numTrials, numN);
    areaFix = zeros(numTrials, numN);
    gainPct = zeros(numTrials, numN);

    for i = 1:numN

        N = Nlist(i);

        fprintf('Processing N = %d\n', N);

        for b = 1:numTrials

            idxExt = randperm(nExt, N);
            idxFix = randperm(nFix, N);

            areaExt(b,i) = boundaryArea( ...
                xExt(idxExt), zExt(idxExt), shrink0);

            areaFix(b,i) = boundaryArea( ...
                xFix(idxFix), zFix(idxFix), shrink0);

            gainPct(b,i) = ...
                (areaExt(b,i) - areaFix(b,i)) ...
                / areaFix(b,i) * 100;
        end
    end

    meanExt = mean(areaExt, 1);
    stdExt  = std(areaExt, 0, 1);

    meanFix = mean(areaFix, 1);
    stdFix  = std(areaFix, 0, 1);

    meanGain = mean(gainPct, 1);
    stdGain  = std(gainPct, 0, 1);

    ciExt = prctile(areaExt, [2.5, 97.5], 1);
    ciFix = prctile(areaFix, [2.5, 97.5], 1);
    ciGain = prctile(gainPct, [2.5, 97.5], 1);

    errorExt = abs(meanExt - AExtFull) ...
        / AExtFull * 100;

    errorFix = abs(meanFix - AFixFull) ...
        / AFixFull * 100;

    convergenceTable = table( ...
        Nlist(:), ...
        meanExt(:)/100, ...
        stdExt(:)/100, ...
        ciExt(1,:)'/100, ...
        ciExt(2,:)'/100, ...
        errorExt(:), ...
        meanFix(:)/100, ...
        stdFix(:)/100, ...
        ciFix(1,:)'/100, ...
        ciFix(2,:)'/100, ...
        errorFix(:), ...
        meanGain(:), ...
        stdGain(:), ...
        ciGain(1,:)', ...
        ciGain(2,:)', ...
        'VariableNames', { ...
        'N', ...
        'MeanAreaExt_cm2', ...
        'StdAreaExt_cm2', ...
        'ExtLower_cm2', ...
        'ExtUpper_cm2', ...
        'ExtRelativeError_pct', ...
        'MeanAreaFix_cm2', ...
        'StdAreaFix_cm2', ...
        'FixLower_cm2', ...
        'FixUpper_cm2', ...
        'FixRelativeError_pct', ...
        'MeanGain_pct', ...
        'StdGain_pct', ...
        'GainLower_pct', ...
        'GainUpper_pct'});

    disp(convergenceTable);

    writetable(convergenceTable, ...
        'workspace_area_convergence.csv');

    % Plot area convergence.
    figure;
    errorbar(Nlist, meanExt/100, stdExt/100, ...
        '-o', 'LineWidth', 1.5);
    hold on;

    errorbar(Nlist, meanFix/100, stdFix/100, ...
        '-s', 'LineWidth', 1.5);

    yline(AExtFull/100, '--');
    yline(AFixFull/100, '--');

    grid on;
    xlabel('Number of sampled configurations, N');
    ylabel('Estimated xz-projected area [cm^2]');
    legend('Extensible', 'Fixed', ...
        'Extensible, 60000 points', ...
        'Fixed, 60000 points', ...
        'Location', 'best');

    % Plot gain convergence.
    figure;
    errorbar(Nlist, meanGain, stdGain, ...
        '-o', 'LineWidth', 1.5);
    hold on;

    yline(GFull, '--');

    grid on;
    xlabel('Number of sampled configurations, N');
    ylabel('Projected area gain [%]');
    legend('Subsample mean \pm standard deviation', ...
        'Full-sample result', ...
        'Location', 'best');

    results.AExtFull_mm2 = AExtFull;
    results.AFixFull_mm2 = AFixFull;
    results.GFull_pct = GFull;
    results.convergenceTable = convergenceTable;
end


function [x, z] = cleanXZ(T)

    x = T.x;
    z = T.z;

    valid = isfinite(x) & isfinite(z);

    points = unique([x(valid), z(valid)], ...
        'rows', 'stable');

    x = points(:,1);
    z = points(:,2);
end


function A_mm2 = boundaryArea(x, z, shrink)

    valid = isfinite(x) & isfinite(z);

    points = unique([x(valid), z(valid)], ...
        'rows', 'stable');

    x = points(:,1);
    z = points(:,2);

    if numel(x) < 3
        error('At least three unique points are required.');
    end

    k = boundary(x, z, shrink);

    A_mm2 = polyarea(x(k), z(k));
end