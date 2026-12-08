function hd_glm(rootDir, outRoot, varargin)
%HD_GLM  Facing-direction GLM for head-direction-like tuning, one per session.
%
%   hd_glm('/Volumes/train_juli/SOLIS/GLM_runauto', '/Volumes/train_juli/SOLIS/HD_output_1f')
%
% Finds every subject x session under rootDir (the GLM_runauto layout:
% *_EventData.txt anywhere below it, functional_scans_split/, rp_txt/) and
% fits one SPM model per session, each run its own SPM session:
%
%   rotate, stand, translate   conditions, as in GridCAT
%   hd_sin<k>, hd_cos<k>       sin(k*theta(t)), cos(k*theta(t)), HRF-convolved
%   rp_*.txt                   the six motion parameters
%
% theta(t) is where the participant faces at every moment of the task, not
% only during translate legs: constant over stand-translate-stand, sweeping
% through each rotate event at the run's own rotation speed, 0 deg at the
% start. Every leg of every run is used. There is no GLM1/GLM2 split:
% hd_score.m holds out whole runs instead.
%
% TR, high-pass filter, microtime, masking threshold and HRF derivatives come
% from spm_options.m, so apart from the direction regressors the model is the
% one GridCAT fits. Needs SPM and the repository root (spm_options.m) on the
% MATLAB path. Writes <outRoot>/<sub>_<ses>_HD/ (SPM.mat, beta images).
%
% Options: 'Fold' (1 = head direction, 2 = axis; default 1), 'Periods'
% (event types that carry the facing direction; default all three,
% {'translate'} is what GridCAT models), 'Prefix' (functional images,
% default 'au' = unsmoothed), 'Subjects', 'Sessions' ({} = all).

p = inputParser;
p.addParameter('Fold',     1);
p.addParameter('Periods',  {'rotate', 'stand', 'translate'});
p.addParameter('Prefix',   'au');
p.addParameter('Subjects', {});
p.addParameter('Sessions', {});
p.parse(varargin{:});
o = p.Results;

if isempty(which('spm')), error('SPM is not on the MATLAB path.'); end
OPT = spm_options();
TR = OPT.TR;
T  = OPT.GLM.microtimeResolution;
T0 = OPT.GLM.microtimeOnset;

spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);

% The canonical HRF, exactly as SPM convolves the conditions with it.
xBF = spm_get_bf(struct('name', 'hrf', 'length', 32, 'order', 1, 'dt', TR/T, 'T', T));
hrf = xBF.bf(:, 1);

% ---- find the runs -------------------------------------------------------
ev  = dir(fullfile(rootDir, '**', '*_EventData.txt'));
ev  = ev(~startsWith({ev.name}, '._'));
tok = regexp({ev.name}, '^(sub-[^_]+)_(ses-[^_]+)_(task-[^_]+)_', 'tokens', 'once');
ok  = ~cellfun(@isempty, tok);
ev  = ev(ok);
tok = vertcat(tok{ok});
if isempty(ev), error('No *_EventData.txt under %s', rootDir); end
ok  = (isempty(o.Subjects) | ismember(tok(:, 1), o.Subjects)) & ...
      (isempty(o.Sessions) | ismember(tok(:, 2), o.Sessions));
ev  = ev(ok);
tok = tok(ok, :);
[sessions, ~, g] = unique(strcat(tok(:, 1), '_', tok(:, 2)));

funcDir = fullfile(rootDir, 'functional_scans_split');
rpDir   = fullfile(rootDir, 'rp_txt');
fprintf('\nHead-direction GLM: %d sessions, %d-fold facing direction during %s\n', ...
        numel(sessions), o.Fold, strjoin(o.Periods, ', '));

for a = 1:numel(sessions)
    idx = find(g == a);
    [~, ord] = sort(tok(idx, 3));
    idx = idx(ord);
    if numel(unique(tok(idx, 3))) < numel(idx)
        error('Two event tables for one task in %s: %s', sessions{a}, strjoin({ev(idx).name}, ', '));
    end

    func = cell(size(idx));
    for r = 1:numel(idx)
        f = dir(fullfile(funcDir, sprintf('%s%s_%s_%s_bold_*.nii', o.Prefix, tok{idx(r), :})));
        f = f(~startsWith({f.name}, '._'));
        vol = str2double(regexp({f.name}, '_(\d+)\.nii$', 'tokens', 'once'));
        [~, ord] = sort(vol);
        func{r} = f(ord);
    end
    if any(cellfun(@isempty, func))
        fprintf('  %s: skipped, no %s functionals for every run in %s\n', sessions{a}, o.Prefix, funcDir);
        continue
    end

    job = struct();
    for r = 1:numel(idx)
        [sub, ses, task] = tok{idx(r), :};
        E = read_events(fullfile(ev(idx(r)).folder, ev(idx(r)).name));
        f = func{r};

        [hs, hc] = facing_regressors(E, numel(f), TR, T, T0, hrf, o.Fold, o.Periods);

        types = unique(E.type, 'stable');
        for c = 1:numel(types)
            m = strcmp(E.type, types{c});
            job.sess(r).cond(c) = struct('name', types{c}, 'onset', E.onset(m), ...
                'duration', E.duration(m), 'tmod', 0, ...
                'pmod', struct('name', {}, 'param', {}, 'poly', {}), 'orth', 1);
        end
        job.sess(r).scans     = strcat(fullfile({f.folder}, {f.name})', ',1');
        job.sess(r).multi     = {''};
        job.sess(r).regress   = struct('name', {sprintf('hd_sin%d', o.Fold), sprintf('hd_cos%d', o.Fold)}, ...
                                       'val', {hs, hc});
        job.sess(r).multi_reg = {fullfile(rpDir, sprintf('rp_%s_%s_%s.txt', sub, ses, task))};
        job.sess(r).hpf       = OPT.GLM.HPF_cutoff;
    end

    % Refitting replaces the old model. SPM would ask first, and cannot
    % without a desktop; with SPM.mat gone it clears the old images itself.
    outDir = fullfile(outRoot, [sessions{a} '_HD']);
    if ~isfolder(outDir), mkdir(outDir); end
    if isfile(fullfile(outDir, 'SPM.mat')), delete(fullfile(outDir, 'SPM.mat')); end
    job.dir     = {outDir};
    job.timing  = struct('units', 'secs', 'RT', TR, 'fmri_t', T, 'fmri_t0', T0);
    job.fact    = struct('name', {}, 'levels', {});
    job.bases.hrf.derivs = OPT.GLM.derivatives;
    job.volt    = 1;
    job.global  = 'None';
    job.mthresh = OPT.GLM.maskingThreshold;
    job.mask    = {''};
    job.cvi     = 'AR(1)';

    matlabbatch = {};
    matlabbatch{1}.spm.stats.fmri_spec = job;
    matlabbatch{2}.spm.stats.fmri_est.spmmat = {fullfile(outDir, 'SPM.mat')};
    matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
    fprintf('  %s: %d runs -> %s\n', sessions{a}, numel(idx), outDir);
    spm_jobman('run', matlabbatch);
end
end


function [hs, hc] = facing_regressors(E, nScans, TR, T, T0, hrf, k, periods)
% sin/cos(k*theta) of the facing direction on SPM's microtime grid, mean-
% centred over the time it is defined and zero elsewhere, convolved with the
% HRF and read out the way SPM reads its conditions: spm_get_ons puts t = 0 s
% at microtime bin 33, spm_fMRI_design samples scan j at bin j*T + T0 + 32.
dt    = TR / T;
nBins = nScans * T + 32;
isRot = strcmp(E.type, 'rotate');
isLeg = ~isnan(E.heading);

% Each rotation turns to the heading of the next leg, along the shorter arc.
% The run's rotation speed comes from the turns themselves; it reveals any
% whole extra spins (a SIRIUS logging artefact) in a rotation that ran long.
target = nan(size(E.onset));
arc    = nan(size(E.onset));
cur    = 0;
for e = 1:numel(E.onset)
    if isRot(e)
        n = find(isLeg & (1:numel(E.onset))' > e, 1);
        if isempty(n), continue; end         % the final turn, cut off by the timer
        target(e) = E.heading(n);
        arc(e)    = mod(target(e) - cur + 180, 360) - 180;
        cur       = target(e);
    elseif isLeg(e)
        cur = E.heading(e);
    end
end
ok    = ~isnan(arc) & arc ~= 0 & E.duration > 0;
speed = median(abs(arc(ok)) ./ E.duration(ok));

theta = nan(nBins, 1);
cur   = 0;
for e = 1:numel(E.onset)
    i0 = round(E.onset(e) / dt) + 33;
    b  = (i0:min(i0 + round(E.duration(e) / dt), nBins))';
    if isRot(e)
        if isnan(arc(e)), continue; end
        turn = arc(e) + sign(arc(e)) * 360 * round((E.duration(e) * speed - abs(arc(e))) / 360);
        th   = cur + turn * ((b - i0) + 0.5) / numel(b);
        cur  = target(e);
    else
        if isLeg(e), cur = E.heading(e); end
        th = repmat(cur, size(b));
    end
    if ismember(E.type{e}, periods), theta(b) = th; end
end

x  = [sind(k * theta), cosd(k * theta)];
on = ~isnan(theta);
x(on, :)  = x(on, :) - mean(x(on, :), 1);
x(~on, :) = 0;
X  = conv2(x, hrf);
X  = X((0:nScans - 1) * T + T0 + 32, :);
hs = X(:, 1);
hc = X(:, 2);
end


function E = read_events(file)
% Parsed as GridCAT's readEventTable does: , ; or tab, sorted by onset.
txt = fileread(file);
txt(txt == char(9) | txt == ',') = ';';
C = textscan(txt, '%s %f %f %f', 'Delimiter', ';');
[E.onset, ord] = sort(C{2});
E.type     = C{1}(ord);
E.duration = C{3}(ord);
E.heading  = C{4}(ord);
end
