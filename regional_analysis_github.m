% Neuromorphometrics Reliability Analysis
% Computes regional metrics (Volume, R2*, MT, PD*, R1) across scan/rescan
% and 1.0/1.5 mm resolutions. Outputs ICC(2,1), WCV, and BCV per region.
%
% Author: Mihály Gayer / Inage, Bern
% Date: 2025-09-19
%
% -------------------------------------------------------------------------
% Setup instructions:
% 1. Adjust the following paths:
%       input_dir_native   = 'path/to/NeuroMorphics_native';
%       input_dir_midav    = 'path/to/NeuroMorphics_midavg';
%       output_dir         = 'path/to/output';
%       support_table_path = 'path/to/Support_neurom_labels_categories.xlsx';
% 2. Run this script in MATLAB.
% 3. Results will be saved to .mat and .xlsx files in output_dir.
%
% NOTE: Region names and categories are taken from the support table
%       (support_table_path). No region names are hardcoded here.
% -------------------------------------------------------------------------

%% Setup
% Parameters
n_scan       = 2; % scan / rescan
n_res        = 2; % 1mm / 1.5mm
n_indicators = 5; % [vol, R2s, MT, PD, R1]
n_regions    = 166;

% User paths (edit these before running)
input_dir_native   = 'path/to/NeuroMorphics_native';
input_dir_midav    = 'path/to/NeuroMorphics_midavg';
output_dir         = 'path/to/output';
support_table_path = 'path/to/Support_neurom_labels_categories.xlsx';

value_filename     = '_Neuromorphics_values_general.mat';

% Get subject list
listing = dir(input_dir_native);
PRs = {listing([listing.isdir]).name};
PRs = PRs(~ismember(PRs, {'.', '..'}));
n_people = numel(PRs);

% Output arrays
aggreg_native = zeros(n_scan, n_res, n_people, n_indicators, n_regions);
aggreg_midav  = zeros(n_scan, n_res, n_people, n_indicators, n_regions);

% 1.a Regional means
for dataset = 1:2
    if dataset == 1
        base = input_dir_native;
        target = aggreg_native;
    else
        base = input_dir_midav;
        target = aggreg_midav;
    end

    for i = 1:n_people
        PR = PRs{i};
        fname = strcat(PR, value_filename);

        for s = 1:n_scan
            for r = 1:n_res
                % Resolution settings
                if r == 1
                    res_str = '1mm';
                    scaleFactor = 1;
                else
                    res_str = '1pt5mm';
                    scaleFactor = 3.375; % voxel volume factor for 1.5 mm?
                end

                % Build path and load
                folderpath = fullfile(base, PR, sprintf('%02d', s), ...
                    sprintf('mt_al_mtflash3d_v2l_%s', res_str));
                info_dir = dir(fullfile(folderpath, '**', fname));
                fpath = fullfile(info_dir.folder, fname);
                load(fpath, 'xA');

                % Compute means
                target(s, r, i, :, :) = extract_means(xA, scaleFactor);
            end
        end
    end

    % Assign back
    if dataset == 1
        aggreg_native = target;
    else
        aggreg_midav = target;
    end
end

% Replace zeros with NaN
aggreg_midav(aggreg_midav == 0)   = NaN;
aggreg_native(aggreg_native == 0) = NaN;

today_str = datestr(now,'yyyy_mm_dd');
save(fullfile(output_dir, ['aggreg_native_' today_str '.mat']), 'aggreg_native');
save(fullfile(output_dir, ['aggreg_midav_'   today_str '.mat']), 'aggreg_midav');

%% 2.a WCV calculation 
WCV_midav  = calc_wcv(aggreg_midav);
WCV_native = calc_wcv(aggreg_native);

%% 2.b BCV calculation 
BCV_midav  = calc_bcv(aggreg_midav);
BCV_native = calc_bcv(aggreg_native);

%% 2.c ICC calculation
k = 2;  % two raters (scan + rescan)
ICC_midav  = zeros(n_res, n_indicators, size(aggreg_midav,5));
ICC_native = zeros(n_res, n_indicators, size(aggreg_native,5));

for res = 1:n_res
    for indicator = 1:n_indicators
        for region = 1:size(aggreg_midav,5)
            mrtx = squeeze(aggreg_midav(:,res,:,indicator,region))';
            ICC_midav(res,indicator,region) = calc_icc(mrtx,k);
            mrtx = squeeze(aggreg_native(:,res,:,indicator,region))';
            ICC_native(res,indicator,region) = calc_icc(mrtx,k);
        end
    end
end

save(fullfile(output_dir, ['ICC_native_' today_str '.mat']), 'ICC_native');
save(fullfile(output_dir, ['ICC_midav_'   today_str '.mat']), 'ICC_midav');

%% 3.a Load support table
support_table = readtable(support_table_path, 'ReadVariableNames', true);

%% 3.b Build Regional Summary Tables
save_regional_summaries(ICC_midav, WCV_midav, BCV_midav, support_table, 'midav', output_dir);
save_regional_summaries(ICC_native, WCV_native, BCV_native, support_table, 'native', output_dir);

%% 3.c Merge left/right regions
colNames = {'Volume_1mm','Volume_1.5mm', ...
            'MTsat_1mm','MTsat_1.5mm', ...
            'PDstar_1mm','PDstar_1.5mm', ...
            'R1_1mm','R1_1.5mm', ...
            'R2star_1mm','R2star_1.5mm'};

T_ICC       = build_metrics_table(ICC_midav, support_table, colNames);
T_WCV       = build_metrics_table(WCV_midav, support_table, colNames);
T_BCV       = build_metrics_table(BCV_midav, support_table, colNames);
T_ICC_m     = merge_lr_regions(T_ICC);
T_WCV_m     = merge_lr_regions(T_WCV);
T_BCV_m     = merge_lr_regions(T_BCV);
save_regional_summaries_merged(T_ICC_m, T_WCV_m, T_BCV_m, 'midav', output_dir);

T_ICC_native   = build_metrics_table(ICC_native, support_table, colNames);
T_WCV_native   = build_metrics_table(WCV_native, support_table, colNames);
T_BCV_native   = build_metrics_table(BCV_native, support_table, colNames);
T_ICC_native_m = merge_lr_regions(T_ICC_native);
T_WCV_native_m = merge_lr_regions(T_WCV_native);
T_BCV_native_m = merge_lr_regions(T_BCV_native);
save_regional_summaries_merged(T_ICC_native_m, T_WCV_native_m, T_BCV_native_m, 'native', output_dir);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Local functions (all included here for single-file use)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% --- 1.a Regional extraction ---
function means = extract_means(xA, scaleFactor)
    n_regions = numel(xA.labels);
    means = zeros(5, n_regions);
    for r = 1:n_regions
        if r == 10 || r == 11
            vol = nansum(xA.labels(r).WM) * scaleFactor;
        else
            vol = nansum(xA.labels(r).GM) * scaleFactor;
        end
        means(1,r) = vol;
        means(2,r) = mean(xA.labels(r).R2s, 'omitnan');
        means(3,r) = mean(xA.labels(r).MT,  'omitnan');
        means(4,r) = mean(xA.labels(r).PD,  'omitnan');
        means(5,r) = mean(xA.labels(r).R1,  'omitnan');
    end
end

% --- 2.a WCV ---
function WCV = calc_wcv(aggreg)
    scan   = squeeze(aggreg(1,:,:,:,:));
    rescan = squeeze(aggreg(2,:,:,:,:));
    scan(scan <= 0)     = NaN;
    rescan(rescan <= 0) = NaN;
    dlog100 = 100*(log(scan) - log(rescan));
    SD100 = std(dlog100, 0, 2, 'omitnan') ./ sqrt(2);
    WCV   = 100*(exp(SD100/100) - 1);
    WCV = squeeze(WCV(:,1,:,:));
    WCV(WCV < 0) = NaN;
end

% --- 2.b BCV ---
function BCV = calc_bcv(aggreg)
    scan   = squeeze(aggreg(1,:,:,:,:));
    rescan = squeeze(aggreg(2,:,:,:,:));
    mean_within = (scan + rescan) / 2;
    mu    = mean(mean_within, 2, 'omitnan');
    sigma = std(mean_within, 0, 2, 'omitnan');
    BCV = 100 * (sigma ./ mu);
    BCV = squeeze(BCV);
    BCV(BCV < 0) = NaN;
end

% --- 2.c ICC ---
function icc = calc_icc(mrtx,k)
    mrtx = double(mrtx);
    valid = all(isfinite(mrtx), 2);
    X = mrtx(valid, :);
    [n, k_in] = size(X);
    if nargin < 2 || isempty(k), k = k_in; end
    if n < 2 || k < 2
        icc = NaN; return;
    end
    grand_mean = mean(X(:));
    row_means  = mean(X, 2);
    col_means  = mean(X, 1);
    SST = sum((X(:) - grand_mean).^2);
    SSR = k * sum((row_means - grand_mean).^2);
    SSC = n * sum((col_means - grand_mean).^2);
    SSE = SST - SSR - SSC;
    MS_R = SSR / (n - 1);
    MS_C = SSC / (k - 1);
    MS_E = SSE / ((n - 1) * (k - 1));
    icc = (MS_R - MS_E) / (MS_R + (k - 1)*MS_E + (k/n)*(MS_C - MS_E));
    if icc < 0, icc = NaN; end
end

% --- 3.b Save regional summaries ---
function save_regional_summaries(ICC, WCV, BCV, support_table, label, output_dir)
    support_labels = support_table(:, {'Label_plot','category'});
    support_labels.Properties.VariableNames = {'Label','Category'};
    colNames = {'Volume_1mm','Volume_1.5mm', ...
                'MTsat_1mm','MTsat_1.5mm', ...
                'PDstar_1mm','PDstar_1.5mm', ...
                'R1_1mm','R1_1.5mm', ...
                'R2star_1mm','R2star_1.5mm'};
    icc_1mm  = round(squeeze(ICC(1,:,:))', 2);
    icc_15mm = round(squeeze(ICC(2,:,:))', 2);
    Regional_ICC = [support_labels, array2table([icc_1mm icc_15mm], 'VariableNames', colNames)];
    wcv_1mm  = round(squeeze(WCV(1,:,:))', 2);
    wcv_15mm = round(squeeze(WCV(2,:,:))', 2);
    Regional_WCV = [support_labels, array2table([wcv_1mm wcv_15mm], 'VariableNames', colNames)];
    bcv_1mm  = round(squeeze(BCV(1,:,:))', 2);
    bcv_15mm = round(squeeze(BCV(2,:,:))', 2);
    Regional_BCV = [support_labels, array2table([bcv_1mm bcv_15mm], 'VariableNames', colNames)];
    todayStr = datestr(now, 'yyyy_mmm_dd');
    out_all = fullfile(output_dir, ['Regional_ICC_WCV_BCV_All_' label '_' todayStr '.xlsx']);
    writetable(Regional_WCV, out_all, 'Sheet', 'WCV');
    writetable(Regional_BCV, out_all, 'Sheet', 'BCV');
    writetable(Regional_ICC, out_all, 'Sheet', 'ICC');
    keep_idx = ~strcmpi(support_table.Drop, 'x');
    out_sel = fullfile(output_dir, ['Regional_ICC_WCV_BCV_Left_Right_sep_' label '_' todayStr '.xlsx']);
    writetable(Regional_WCV(keep_idx,:), out_sel, 'Sheet', 'WCV');
    writetable(Regional_BCV(keep_idx,:), out_sel, 'Sheet', 'BCV');
    writetable(Regional_ICC(keep_idx,:), out_sel, 'Sheet', 'ICC');
end

% --- 3.c Build metrics table ---
function T = build_metrics_table(M, support_table, colNames)
    keep_idx = ~strcmpi(support_table.Drop, 'x');
    labels   = cellstr(support_table.Label_plot(keep_idx));
    cats     = cellstr(support_table.category(keep_idx));
    m1 = round(squeeze(M(1,:,keep_idx))', 2);
    m2 = round(squeeze(M(2,:,keep_idx))', 2);
    vals = [m1 m2];
    T = table(labels, cats, vals(:,1), vals(:,2), vals(:,3), vals(:,4), ...
              vals(:,5), vals(:,6), vals(:,7), vals(:,8), vals(:,9), vals(:,10), ...
              'VariableNames', [{'Label','Category'}, colNames]);
end

% --- 3.c Merge LR regions ---
function Tm = merge_lr_regions(T)
    colNames = T.Properties.VariableNames(3:end);
    labels   = T.Label;
    cats     = T.Category;
    base  = regexprep(labels,'^(Left|Right)\s+','');
    uniqueBase = unique(base,'stable');
    out_labels = {}; out_cats = {}; out_vals = [];
    for i = 1:numel(uniqueBase)
        idx = strcmp(base, uniqueBase{i});
        if sum(idx)==2
            out_labels{end+1,1} = uniqueBase{i};
            out_cats{end+1,1}   = unique(cats(idx));
            out_vals(end+1,:)   = mean(table2array(T(idx, colNames)),1,'omitnan');
        elseif sum(idx)==1
            out_labels{end+1,1} = labels{idx};
            out_cats{end+1,1}   = cats{idx};
            out_vals(end+1,:)   = table2array(T(idx, colNames));
        end
    end
    Tm = array2table(out_vals,'VariableNames',colNames);
    Tm = addvars(Tm, out_labels, out_cats,'Before',1,'NewVariableNames',{'Label','Category'});
end

% --- 3.c Save merged summaries ---
function save_regional_summaries_merged(T_ICC, T_WCV, T_BCV, label, output_dir)
    todayStr = datestr(now,'yyyy_mmm_dd');
    out_path = fullfile(output_dir, ['Regional_ICC_WCV_BCV_Merged_' label '_' todayStr '.xlsx']);
    if exist(out_path, 'file'), delete(out_path); end
    writetable(T_WCV, out_path, 'Sheet', 'WCV');
    writetable(T_BCV, out_path, 'Sheet', 'BCV');
    writetable(T_ICC, out_path, 'Sheet', 'ICC');
end
