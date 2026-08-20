function sensitivityTable = boundary_sensitivity(csvExt, csvFix)

    csvExt = 'pointcloud_xz_slice_points_45-150.csv';
    csvFix = 'pointcloud_xz_slice_points_GR.csv';

    T_ext = readtable(csvExt);
    T_fix = readtable(csvFix);

    [xExt, zExt] = cleanXZ(T_ext);
    [xFix, zFix] = cleanXZ(T_fix);

    shrinkList = [0.75, 0.80, 0.85, 0.90, 0.95];

    AExt = zeros(size(shrinkList));
    AFix = zeros(size(shrinkList));
    Gain = zeros(size(shrinkList));

    for i = 1:numel(shrinkList)

        s = shrinkList(i);

        AExt(i) = boundaryArea(xExt, zExt, s);
        AFix(i) = boundaryArea(xFix, zFix, s);

        Gain(i) = ...
            (AExt(i) - AFix(i)) / AFix(i) * 100;
    end

    sensitivityTable = table( ...
        shrinkList(:), ...
        AExt(:)/100, ...
        AFix(:)/100, ...
        Gain(:), ...
        'VariableNames', { ...
        'ShrinkFactor', ...
        'ExtensibleArea_cm2', ...
        'FixedArea_cm2', ...
        'AreaGain_pct'});

    disp(sensitivityTable);

    writetable(sensitivityTable, ...
        'workspace_boundary_sensitivity.csv');
end