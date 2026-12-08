function hd_score(hdRoot, roiDir, varargin)
%HD_SCORE  Cross-run head-direction tuning scores from hd_glm.m output.
%
%   hd_score('/Volumes/train_juli/SOLIS/HD_output_1f', '/Volumes/train_juli/SOLIS/GLM_runauto/ROI')
%
% For every <sub>_<ses>_HD folder, every ROI mask of that session and the
% back of the brain, each run is held out in turn. A voxel's tuning vector is
% b = (b_cos, b_sin) in percent of its run's constant; the training vector
% is the mean b over the other runs.
%
%   shared     held-out b projected on ONE direction for the whole ROI, the
%              mean training vector. This is what GridCAT's GLM2 tests.
%   voxelwise  held-out b projected on EACH voxel's own training direction.
%              This is what head-direction cells predict: their preferred
%              directions are spread around the circle, so voxels can only
%              differ in their tuning, not share one.
%   agree      mean cos of the angle between held-out and training
%              direction, amplitude ignored (1 = identical, 0 = chance).
%   shared_deg the ROI's training direction in degrees (an orientation in
%              0..360/k for k-fold). The same value in every subject points
%              at the environment (what is in view), not at head direction.
%
% The held-out run shares no data with the training runs, so all three are
% 0 under the null whatever the noise looks like. Each is a mean over the
% voxels of one session: test them across subjects, never across voxels.
%
% 'back' is the rear 30% of the brain along the scanner's y axis (brain =
% SPM's usual implicit mask, 0.8 x the global mean): mostly visual cortex.
% The scene changes with facing direction, so it is the positive control.
% If it is not clearly positive, nothing else in the table means anything.
%
% Writes <hdRoot>/hd_scores.csv, one row per session x ROI x held-out run,
% and <sub>_<ses>_HD/hd_voxelwise.nii (voxelwise per voxel, mean over
% held-out runs) to see WHERE the tuning is. Options: 'MaskPattern'
% (default '*_mask.nii'), 'CSV'.

p = inputParser;
p.addParameter('MaskPattern', '*_mask.nii');
p.addParameter('CSV', '');
p.parse(varargin{:});
o = p.Results;
csvPath = o.CSV;
if isempty(csvPath), csvPath = fullfile(hdRoot, 'hd_scores.csv'); end

d = dir(fullfile(hdRoot, 'sub-*_ses-*_HD'));
d = d([d.isdir]);
if isempty(d), error('No <sub>_<ses>_HD folders in %s', hdRoot); end
rows = {};

for a = 1:numel(d)
    tok  = regexp(d(a).name, '^(sub-[^_]+)_(ses-[^_]+)_HD$', 'tokens', 'once');
    sdir = fullfile(d(a).folder, d(a).name);
    S    = load(fullfile(sdir, 'SPM.mat'));
    SPM  = S.SPM;
    nRuns = numel(SPM.Sess);
    k = str2double(regexp(strjoin(SPM.xX.name), 'hd_sin(\d+)', 'tokens', 'once'));

    Vm = spm_vol(fullfile(sdir, 'mask.nii'));
    M  = spm_read_vols(Vm) > 0;
    B  = nan(nnz(M), 2, nRuns);
    C0 = nan(nnz(M), nRuns);
    for r = 1:nRuns
        C0(:, r)   = read_beta(sdir, SPM, sprintf('Sn(%d) constant', r), M);
        B(:, 1, r) = read_beta(sdir, SPM, sprintf('Sn(%d) hd_cos%d', r, k), M) ./ C0(:, r) * 100;
        B(:, 2, r) = read_beta(sdir, SPM, sprintf('Sn(%d) hd_sin%d', r, k), M) ./ C0(:, r) * 100;
    end
    good = all(C0 > 0, 2) & all(isfinite(B), [2 3]);

    % training direction per voxel and the held-out run's scores
    U  = nan(nnz(M), 2, nRuns);
    vw = nan(nnz(M), nRuns);
    ag = nan(nnz(M), nRuns);
    for s = 1:nRuns
        bt = mean(B(:, :, setdiff(1:nRuns, s)), 3);
        U(:, :, s) = bt;
        ut = bt ./ vecnorm(bt, 2, 2);
        bs = B(:, :, s);
        vw(:, s) = sum(bs .* ut, 2);
        ag(:, s) = sum(bs ./ vecnorm(bs, 2, 2) .* ut, 2);
    end

    % ROIs: the back of the brain, then this session's masks
    c  = mean(C0, 2);
    g  = mean(c(good & c > mean(c(good)) / 8));
    inBrain = good & c > 0.8 * g;
    [vi, vj, vk] = ind2sub(Vm.dim, find(M));
    y   = (Vm.mat(2, :) * [vi vj vk ones(size(vi))]')';
    cut = min(y(inBrain)) + 0.3 * (max(y(inBrain)) - min(y(inBrain)));
    rois = {'back'};
    sel  = {inBrain & y <= cut};
    mf = dir(fullfile(roiDir, ['*' tok{1} '_' tok{2} '_' o.MaskPattern]));
    mf = mf(~startsWith({mf.name}, '._'));
    for m = 1:numel(mf)
        Vr = spm_vol(fullfile(mf(m).folder, mf(m).name));
        if ~isequal(Vr.dim, Vm.dim)
            error('%s is not on the functional grid of %s', mf(m).name, sdir);
        end
        R = spm_read_vols(Vr) > 0.5;
        rois{end+1} = regexprep(mf(m).name, ['^.*' tok{2} '_|_mask\.nii$'], '');   %#ok<AGROW>
        sel{end+1}  = good & R(M);                                                    %#ok<AGROW>
    end

    for q = 1:numel(rois)
        v = sel{q};
        for s = 1:nRuns
            Ut = mean(U(v, :, s), 1);
            shared = mean(B(v, :, s) * (Ut' / norm(Ut)));
            rows(end+1, :) = {tok{1}, tok{2}, rois{q}, s, nnz(v), shared, ...
                mean(vw(v, s)), mean(ag(v, s)), mod(atan2d(Ut(2), Ut(1)), 360) / k};   %#ok<AGROW>
        end
    end

    out = nan(Vm.dim);
    tmp = mean(vw, 2);
    tmp(~good) = NaN;
    out(M) = tmp;
    Vo = Vm;
    Vo.fname = fullfile(sdir, 'hd_voxelwise.nii');
    Vo.dt = [spm_type('float32') spm_platform('bigend')];
    Vo.descrip = 'held-out tuning along each voxel''s own direction, % signal';
    spm_write_vol(Vo, out);
    fprintf('  %s %s: %s\n', tok{1}, tok{2}, strjoin(rois, ', '));
end

Tb = cell2table(rows, 'VariableNames', {'subject', 'session', 'roi', 'test_run', ...
    'n_voxels', 'shared', 'voxelwise', 'agree', 'shared_deg'});
writetable(Tb, csvPath);
fprintf('\nWrote %s\n', csvPath);

% Across subjects: runs and sessions averaged within each subject first.
fprintf('\n%-26s %4s  %-22s %-22s %-22s\n', 'roi', 'subj', 'shared %', 'voxelwise %', 'agree');
for roi = unique(Tb.roi)'
    t = Tb(strcmp(Tb.roi, roi{1}) & Tb.n_voxels > 0, :);
    [subs, ~, j] = unique(t.subject);
    line = sprintf('%-26s %4d', roi{1}, numel(subs));
    for col = {'shared', 'voxelwise', 'agree'}
        x = accumarray(j, t.(col{1}), [], @mean);
        [tv, pv] = one_sample_t(x);
        line = [line sprintf('  %+.4f t=%5.2f p=%.3f', mean(x), tv, pv)]; %#ok<AGROW>
    end
    fprintf('%s\n', line);
end
end


function v = read_beta(sdir, SPM, name, M)
j = find(strcmp(SPM.xX.name, name));
if numel(j) ~= 1, error('No single column named "%s" in %s', name, sdir); end
v = spm_read_vols(spm_vol(fullfile(sdir, SPM.Vbeta(j).fname)));
v = v(M);
end


function [t, p] = one_sample_t(x)
n = numel(x);
t = mean(x) / (std(x) / sqrt(n));
p = betainc((n - 1) / (n - 1 + t^2), (n - 1) / 2, 0.5);   % two-sided
end
