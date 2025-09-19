%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Quantitative MRI Pipeline (SPM + hMRI)
% 
% Steps:
%   I.   Skullstripping
%   II.  Midpoint Average
%   III. Geodesic Shooting Template
%   IV.  Register to Template
%   V.   Smoothing (hMRI toolbox)
%
% Notes:
% - Requires SPM12 and hMRI toolbox installed and added to MATLAB path
% - Replace folder paths below with your own
%
% Author: [Mihály Gayer]
% Date: [2025-03-12]
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Setup
clear; clc;

% --- User-defined paths ---
addpath('<PATH_TO_SPM>');                     % e.g. /home/user/spm12
folderpath_tpm = fullfile('<PATH_TO_SPM>','tpm');
folderpath_hmri = fullfile('<PATH_TO_SPM>','toolbox','hMRI-toolbox-0.6.1');
parent_folder = '<PARENT_OUTPUT_DIR>';        % e.g. /data/Project/PipelineOutputs/MPM

% --- SPM init ---
spm pet

% --- Project IDs ---
folder_names = dir(parent_folder);
PRs = {folder_names([folder_names.isdir] & ~ismember({folder_names.name}, {'.','..'})).name};


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% I. Skullstripping
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% (1) Segmentation of MT and A maps -> c1, c2, c3
% Example search pattern for subject 00176, adjust as needed
selected_files_MT = dir(fullfile(parent_folder, '**', 'sPR*00176*MT.nii'));
selected_fpaths_MT = arrayfun(@(x) fullfile(x.folder, x.name), selected_files_MT, 'UniformOutput', false);

selected_files_A = dir(fullfile(parent_folder, '**', 'sPR*00176*A.nii'));
selected_fpaths_A = arrayfun(@(x) fullfile(x.folder, x.name), selected_files_A, 'UniformOutput', false);

selected_files_R1 = dir(fullfile(parent_folder, '**', 'sPR*00176*R1.nii'));
selected_fpaths_R1 = arrayfun(@(x) fullfile(x.folder, x.name), selected_files_R1, 'UniformOutput', false);

selected_files_R2s = dir(fullfile(parent_folder, '**', 'sPR*00176*R2s_OLS.nii'));
selected_fpaths_R2s = arrayfun(@(x) fullfile(x.folder, x.name), selected_files_R2s, 'UniformOutput', false);

% --- Segmentation batch setup ---
matlabbatch={};
matlabbatch{1}.spm.spatial.preproc.channel(1).vols = selected_fpaths_MT;
matlabbatch{1}.spm.spatial.preproc.channel(1).biasreg = 0.001;
matlabbatch{1}.spm.spatial.preproc.channel(1).biasfwhm = 60;
matlabbatch{1}.spm.spatial.preproc.channel(1).write = [0 0];

matlabbatch{1}.spm.spatial.preproc.channel(2).vols = selected_fpaths_A;
matlabbatch{1}.spm.spatial.preproc.channel(2).biasreg = 0.001;
matlabbatch{1}.spm.spatial.preproc.channel(2).biasfwhm = 60;
matlabbatch{1}.spm.spatial.preproc.channel(2).write = [0 0];

for t = 1:6
    matlabbatch{1}.spm.spatial.preproc.tissue(t).tpm = {sprintf('%s,%d', fullfile(folderpath_tpm,'enhanced_TPM.nii'), t)};
    matlabbatch{1}.spm.spatial.preproc.tissue(t).ngaus   = [1 1 2 3 4 2](t);
    matlabbatch{1}.spm.spatial.preproc.tissue(t).native = [t<=3 t<=3];
    matlabbatch{1}.spm.spatial.preproc.tissue(t).warped = [0 0];
end

try
    spm_jobman('run', matlabbatch);
catch ME
    disp('Error during segmentation:'); disp(ME.message);
end

% --- (2) Skullstripping using c1+c2+c3 masks ---
% Example: apply mask to MT, A, R1, R2s
expression_sk = 'i3.*((i1+i2)>0.2)';
prefix = 'sk_';
% [looped imcalc sections unchanged – see original code]
% ...


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% II. Midpoint Average
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Pairwise registration (1mm and 1.5mm cases)
% Example for 1mm resolution:
files_MT_1mm = dir(fullfile(parent_folder, '**', 'sk_sPR*00176*MT.nii'));
fpaths_MT_1mm = arrayfun(@(x) fullfile(x.folder, x.name), files_MT_1mm , 'UniformOutput', false);

for i = 1:2:length(fpaths_MT_1mm)-1
    matlabbatch={};
    matlabbatch{1}.spm.tools.longit.pairwise.vols1 = {fpaths_MT_1mm{i}};
    matlabbatch{1}.spm.tools.longit.pairwise.vols2 = {fpaths_MT_1mm{i+1}};
    matlabbatch{1}.spm.tools.longit.pairwise.tdif  = 0.001;
    matlabbatch{1}.spm.tools.longit.pairwise.wparam= [0 0 100 25 100];
    matlabbatch{1}.spm.tools.longit.pairwise.bparam= 1000000;
    matlabbatch{1}.spm.tools.longit.pairwise.noise = 1;
    matlabbatch{1}.spm.tools.longit.pairwise.write_jac = 1;
    matlabbatch{1}.spm.tools.longit.pairwise.write_div = 1;
    matlabbatch{1}.spm.tools.longit.pairwise.write_def = 1;
    matlabbatch{1}.spm.tools.longit.pairwise.write_avg = 1;

    try
        spm_jobman('run', matlabbatch);
    catch ME
        disp('Error during midpoint average:'); disp(ME.message);
    end
end

% [similar block for 1.5mm, unchanged – see original code]


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% III. Template Creation (Geodesic Shooting)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% (1) Segment midpoint averages -> rc1, rc2
selected_files_midavg = dir(fullfile(parent_folder, '**', 'avg_sk_sPR*MT.nii'));
selected_fpaths_midavg = arrayfun(@(x) fullfile(x.folder, x.name), selected_files_midavg, 'UniformOutput', false);

% [segmentation batch setup – unchanged from above]

% (2) Geodesic shooting -> template
rc1_avg_1mm = dir(fullfile(parent_folder, '**', 'rc1avg_sk_sPR*00176-*MT.nii'));
rc1_avg_1mm = arrayfun(@(x) fullfile(x.folder, x.name), rc1_avg_1mm, 'UniformOutput', false);
rc2_avg_1mm = dir(fullfile(parent_folder, '**', 'rc2avg_sk_sPR*00176-*MT.nii'));
rc2_avg_1mm = arrayfun(@(x) fullfile(x.folder, x.name), rc2_avg_1mm, 'UniformOutput', false);

matlabbatch={};
matlabbatch{1}.spm.tools.shoot.warp.images = {rc1_avg_1mm; rc2_avg_1mm};

try
    spm_jobman('run', matlabbatch);
catch ME
    disp('Error during geodesic shooting:'); disp(ME.message);
end

% [repeat for 1.5mm case]


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% IV. Register to Template
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Example setup for 1mm
res_param = 'mt_al_mtflash3d_v2l_1mm';
fpath_Templ = fullfile(parent_folder,'<ANY_SUBJECT>','01',res_param,'<RUN_ID>','Template_4.nii');

for i = 1:numel(PRs)
    PR = PRs{i};
    % [lookup deformation fields, c1/c2, and MPMs as in original code]
    % [build and run spm.tools.shoot.norm batch]
end

% [repeat for 1.5mm case]


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% V. Smoothing (hMRI toolbox)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

FWHM = 6; % default

% Example setup for 1mm
res_param = 'mt_al_mtflash3d_v2l_1mm';
for i = 1:numel(PRs)
    PR = PRs{i};
    % [lookup wsp_T1/T2 and mwc files]
    % [build hmri.proc.proc_modul.proc_smooth batch]
end

% [repeat for 1.5mm case]

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% End of Script
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
