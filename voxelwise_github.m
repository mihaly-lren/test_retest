%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Voxelwise Reliability Metrics for Quantitative MRI
%
% Computes:
%   1. Diff-log (Aye et al., 2022; log-percent difference between scan/rescan)
%   2. WCV (within-subject coefficient of variation)
%   3. BCV (between-subject coefficient of variation)
%   4. ICC(2,1) (two-way random effects, absolute agreement, single measure)
%
% Requirements:
%   - SPM12 installed and added to MATLAB path
%   - Mask files (GM, WM, cortical, subcortical, cerebellum) available
%   - Data organized as scan/rescan pairs (sp_T1, sp_T2) for each subject
%
% Author: [Mihály Gayer]
% Date: [2025-03-12]
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Setup
clear; clc;

% --- User-defined paths ---
addpath('<PATH_TO_SPM>');              % e.g. /home/user/spm12
folderpath_tpm = '<PATH_TO_TPM>';      % e.g. /home/user/spm12/tpm
base_fpath = '<PATH_TO_PIPELINE>';     % parent folder with subject directories

% --- Subject count ---
listing = dir(base_fpath);
PRs = {listing([listing.isdir]).name};
PRs = PRs(~ismember(PRs, {'.','..'}));
n = numel(PRs);

% --- Parameters ---
MPMs = {'MT.nii','A.nii','R1.nii','R2s_OLS.nii'};
resolutions = {'00176-','00120-'}; % e.g., 1mm / 1.5mm codes
waps = {'wap1_w','wap2_w'};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% I. Diff-log Calculation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% For each subject, compute |100*log(scan) - 100*log(rescan)|
for i = 1:numel(MPMs)
    for j = 1:numel(resolutions)
        for w = 1:numel(waps)
            MPM = MPMs{i}; res = resolutions{j}; wap = waps{w};

            pattern_T1 = [wap,'sp_T1*',res,'*',MPM];
            pattern_T2 = [wap,'sp_T2*',res,'*',MPM];

            fpath_T1 = dir(fullfile(base_fpath,'**',pattern_T1));
            fpath_T2 = dir(fullfile(base_fpath,'**',pattern_T2));

            if numel(fpath_T1) ~= n || numel(fpath_T2) ~= n
                warning('Not all subjects found for %s %s %s', MPM,res,wap);
                continue;
            end

            matlabbatch = {};
            for h = 1:n
                T1_file = fullfile(fpath_T1(h).folder,fpath_T1(h).name);
                T2_file = fullfile(fpath_T2(h).folder,fpath_T2(h).name);
                [~,T1_name,T1_ext] = fileparts(T1_file);

                output_file = fullfile(fpath_T1(h).folder, ...
                    ['diff_log_' T1_name T1_ext]);

                matlabbatch{h}.spm.util.imcalc.input = {T1_file; T2_file};
                matlabbatch{h}.spm.util.imcalc.output = output_file;
                matlabbatch{h}.spm.util.imcalc.outdir = {fpath_T1(h).folder};
                matlabbatch{h}.spm.util.imcalc.expression = ...
                    'abs(100*log(i1) - 100*log(i2))';
            end
            spm_jobman('run',matlabbatch);
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% II. WCV (Within-subject Coefficient of Variation)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Based on subject-level diff_log maps (masked GM/WM, etc.)
for i = 1:numel(MPMs)
    for j = 1:numel(resolutions)
        MPM = MPMs{i}; res = resolutions{j};

        masks = {'GM','cortical','subcortical','cerebellum','WM'};
        wap_map = containers.Map( ...
            {'GM','cortical','subcortical','cerebellum','WM'}, ...
            {'wap1_w','wap1_w','wap1_w','wap1_w','wap2_w'} );

        for m = 1:numel(masks)
            mask = masks{m}; wap = wap_map(mask);
            pattern = [mask '_diff_log_' wap '*',res,'*',MPM];
            diff_files = dir(fullfile(base_fpath,'**',pattern));

            if numel(diff_files) ~= n
                warning('Not all subjects found for %s %s %s',MPM,res,mask);
                continue;
            end

            first_vol = spm_read_vols(spm_vol(fullfile(diff_files(1).folder, ...
                diff_files(1).name)));
            [dimX,dimY,dimZ] = size(first_vol);
            all_data = zeros(dimX,dimY,dimZ,n);

            for s = 1:n
                fpath = fullfile(diff_files(s).folder,diff_files(s).name);
                all_data(:,:,:,s) = spm_read_vols(spm_vol(fpath));
            end

            % voxelwise SD across subjects, divided by sqrt(2)
            SD = std(all_data,0,4)/sqrt(2);
            WCV = 100*(exp(SD/100)-1); % Aye et al., 2022

            header = spm_vol(fullfile(diff_files(1).folder,diff_files(1).name));
            header.fname = fullfile(diff_files(1).folder, ...
                [mask '_WCV_' wap '_' res '_' MPM]);
            header.dt(1) = spm_type('float32');
            spm_write_vol(header,WCV);
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% III. BCV (Between-subject Coefficient of Variation)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Step 1: Compute subject-level scan-rescan averages
% Step 2: Across subjects, compute voxelwise mean & std
for i = 1:numel(MPMs)
    for j = 1:numel(resolutions)
        for w = 1:numel(waps)
            MPM = MPMs{i}; res = resolutions{j}; wap = waps{w};

            pattern_T1 = [wap,'sp_T1*',res,'*',MPM];
            pattern_T2 = [wap,'sp_T2*',res,'*',MPM];

            fpath_T1 = dir(fullfile(base_fpath,'**',pattern_T1));
            fpath_T2 = dir(fullfile(base_fpath,'**',pattern_T2));

            if numel(fpath_T1) ~= n || numel(fpath_T2) ~= n
                warning('Not all subjects found for %s %s %s',MPM,res,wap);
                continue;
            end

            % Create mean files (subject-level)
            matlabbatch = {};
            for h = 1:n
                T1_file = fullfile(fpath_T1(h).folder,fpath_T1(h).name);
                T2_file = fullfile(fpath_T2(h).folder,fpath_T2(h).name);
                [~,T1_name,T1_ext] = fileparts(T1_file);
                output_file = fullfile(fpath_T1(h).folder, ...
                    ['mean_' T1_name T1_ext]);

                matlabbatch{h}.spm.util.imcalc.input = {T1_file; T2_file};
                matlabbatch{h}.spm.util.imcalc.output = output_file;
                matlabbatch{h}.spm.util.imcalc.expression = '(i1+i2)/2';
            end
            spm_jobman('run',matlabbatch);

            % Collect mean files
            mean_files = dir(fullfile(base_fpath,'**',['mean_',wap,'*',res,'*',MPM]));
            if numel(mean_files) ~= n, continue; end

            first_vol = spm_read_vols(spm_vol(fullfile(mean_files(1).folder, ...
                mean_files(1).name)));
            [dimX,dimY,dimZ] = size(first_vol);
            all_data = zeros(dimX,dimY,dimZ,n);

            for s = 1:n
                fpath = fullfile(mean_files(s).folder,mean_files(s).name);
                all_data(:,:,:,s) = spm_read_vols(spm_vol(fpath));
            end

            MEAN = mean(all_data,4);
            SD = std(all_data,0,4);
            BCV = 100*(SD./MEAN);

            header = spm_vol(fullfile(mean_files(1).folder,mean_files(1).name));
            header.fname = fullfile(mean_files(1).folder, ...
                ['BCV_' wap '_' res '_' MPM]);
            header.dt(1) = spm_type('float32');
            spm_write_vol(header,BCV);
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% IV. ICC (2,1) - Koo & Li 2016
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

k = 2; % scan/rescan
for i = 1:numel(MPMs)
    for j = 1:numel(resolutions)
        for w = 1:numel(waps)
            MPM = MPMs{i}; res = resolutions{j}; wap = waps{w};

            pattern_T1 = [wap,'sp_T1*',res,'*',MPM];
            pattern_T2 = [wap,'sp_T2*',res,'*',MPM];

            fpath_T1 = dir(fullfile(base_fpath,'**',pattern_T1));
            fpath_T2 = dir(fullfile(base_fpath,'**',pattern_T2));

            if numel(fpath_T1) ~= n || numel(fpath_T2) ~= n
                warning('Not all subjects found for %s %s %s',MPM,res,wap);
                continue;
            end

            fpath_first = fullfile(fpath_T1(1).folder,fpath_T1(1).name);
            first_vol = spm_read_vols(spm_vol(fpath_first));
            [dimX,dimY,dimZ] = size(first_vol);

            aggregate = zeros(dimX,dimY,dimZ,n,2);

            for h = 1:n
                T1_file = fullfile(fpath_T1(h).folder,fpath_T1(h).name);
                T2_file = fullfile(fpath_T2(h).folder,fpath_T2(h).name);
                aggregate(:,:,:,h,1) = spm_read_vols(spm_vol(T1_file));
                aggregate(:,:,:,h,2) = spm_read_vols(spm_vol(T2_file));
            end

            ICC = zeros(dimX,dimY,dimZ);
            for x = 1:dimX
                for y = 1:dimY
                    for z = 1:dimZ
                        mrtx = squeeze(aggregate(x,y,z,:,:)); % n x 2
                        grand_mean = mean(mrtx(:));
                        row_means = mean(mrtx,2);
                        col_means = mean(mrtx,1);

                        SST = sum((mrtx(:)-grand_mean).^2);
                        SSR = k*sum((row_means-grand_mean).^2);
                        MS_R = SSR/(n-1);

                        SSC = n*sum((col_means-grand_mean).^2);
                        MS_C = SSC/(k-1);

                        SSE = SST-SSR-SSC;
                        MS_E = SSE/((n-1)*(k-1));

                        icc = (MS_R-MS_E) / (MS_R + (k-1)*MS_E + (k/n)*(MS_C-MS_E));
                        ICC(x,y,z) = icc;
                    end
                end
            end

            header = spm_vol(fpath_first);
            header.fname = fullfile(fpath_T1(1).folder, ...
                ['ICC_' wap '_' res '_' MPM]);
            header.dt(1) = spm_type('float32');
            spm_write_vol(header,ICC);
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% End of Script
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
