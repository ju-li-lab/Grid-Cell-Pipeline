function vdmFile = run_spm_scope(epiRef, reverseFile, funcDir, fmapDir, CFG, taskLabel)
% RUN_SPM_SCOPE  VDM for one task from the reverse-PE EPI, with SPM's SCOPE.
%
% SCOPE (SPM25+, Batch > Tools > Spatial Tools > SCOPE) is SPM's
% re-implementation of FSL topup. It finds the displacement u along the
% second voxel axis for which the task EPI sampled at y+u matches the
% reverse-PE EPI sampled at y-u, and writes u in voxels with the sign
% Realign & Unwarp reads, so the VDM needs no conversion.
%
% The same-PE image is volume 1 of THIS task. The VDM therefore sits on this
% task's voxel grid, at the head position of this task's first volume, which
% is where Realign & Unwarp applies each run's VDM.
%
% Settings: C.scope in spm_options.m, handed to the SCOPE batch as they are.
%
% Work files go to fmap/scope_task-<label>/, out of reach of anything that
% globs func/. That folder keeps the two input volumes and SCOPE's corrected
% versions of them (scope_*), for looking at what SCOPE did. Only the VDM is
% copied out, to func/vdm_task-<label>.nii, the name the realign stage reads.

workDir = fullfile(fmapDir, ['scope_task-' taskLabel]);
if isfolder(workDir), rmdir(workDir, 's'); end
mkdir(workDir);

same = first_volume(epiRef,      fullfile(workDir, 'bold_vol1.nii'));
opp  = first_volume(reverseFile, fullfile(workDir, 'reverse_vol1.nii'));

job          = CFG.spm.scope;
job.vol1     = {[same ',1']};
job.vol2     = {[opp ',1']};
job.vdm_prior_select.no_vdm_prior = [];
job.outdir   = {workDir};
job.prefix   = 'vdm5_';
matlabbatch  = {};
matlabbatch{1}.spm.tools.spatial.scope = job;

% SCOPE draws every iteration into SPM's Graphics window. Under MATLAB R2026b
% that drawing now and then fails ("Dot indexing is not supported for
% variables of type double" in subplot), at random, while the estimate itself
% is fine. SCOPE writes nothing until it finishes and gives the same answer
% every time, so a failed run is simply repeated in a fresh window.
for attempt = 1:3
    delete(findall(allchild(0), 'Flat', 'Tag', 'Graphics'));
    try
        spm_jobman('run', matlabbatch);
        break
    catch ME
        if attempt == 3, rethrow(ME); end
        fprintf('  SCOPE failed (attempt %d): %s\n  Trying again.\n', attempt, ME.message);
    end
end

% SCOPE's corrected images are NaN where y+u leaves the field of view. A NaN
% in the VDM would spread through Unwarp's spline coefficients, so the VDM
% gets the same treatment, to be safe.
V = spm_vol(fullfile(workDir, 'vdm5_bold_vol1.nii'));
Y = spm_read_vols(V);
Y(~isfinite(Y)) = 0;

vdmFile   = fullfile(funcDir, sprintf('vdm_task-%s.nii', taskLabel));
V.fname   = vdmFile;
V.dt      = [spm_type('float32') spm_platform('bigend')];
V.pinfo   = [1; 0; 0];
V.descrip = 'VDM from SPM SCOPE';
V = rmfield(V, 'private');
spm_write_vol(V, Y);

% How well the two images agree before and after SCOPE corrected them.
a = spm_read_vols(spm_vol(same));
b = spm_read_vols(spm_vol(opp));
ca = spm_read_vols(spm_vol(fullfile(workDir, 'scope_bold_vol1.nii')));
cb = spm_read_vols(spm_vol(fullfile(workDir, 'scope_reverse_vol1.nii')));
s = sort(a(:));
brain = a > 0.15 * s(round(0.995 * numel(s))) & isfinite(ca) & isfinite(cb);
r0 = corrcoef(a(brain), b(brain));
r1 = corrcoef(ca(brain), cb(brain));
fprintf('  VDM task-%s: peak shift %.2f voxels in the brain (%.2f anywhere); task vs reverse image r = %.3f -> %.3f\n', ...
    taskLabel, max(abs(Y(brain))), max(abs(Y(:))), r0(1,2), r1(1,2));
end

function out = first_volume(in, out)
% FIRST_VOLUME  Volume 1 of a (4D) image as a 3D float NIfTI with SPM's header.
V = spm_vol(regexp(in, '^[^,]+', 'match', 'once'));
V = V(1);
Y = spm_read_vols(V);
V = rmfield(V, 'private');
V.fname = out;
V.n     = [1 1];
V.dt    = [spm_type('float32') spm_platform('bigend')];
V.pinfo = [1; 0; 0];
spm_write_vol(V, Y);
end
