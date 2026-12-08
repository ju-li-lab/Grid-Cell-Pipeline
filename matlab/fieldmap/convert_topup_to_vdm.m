function vdm_out = convert_topup_to_vdm(topupPrefix, epiRef, funcDir, CFG, taskLabel)
% CONVERT_TOPUP_TO_VDM  Convert FSL topup field to SPM-compatible VDM.
%
% The topup field (in Hz) is converted to a voxel displacement map in VOXELS:
% VDM = field_Hz * readout_s, negated when the BOLD is labelled with a
% negative PE direction (see the sign note below).
%
% The VDM is then written as a NIfTI in funcDir for use with SPM Realign&Unwarp.

fieldFile = sprintf('%s_field.nii.gz', topupPrefix);
if ~isfile(fieldFile)
    % Topup output made outside this pipeline may not be compressed
    fieldFile = sprintf('%s_field.nii', topupPrefix);
end
assert(isfile(fieldFile), 'Topup field not found: %s_field.nii[.gz]', topupPrefix);

% Convert to .nii for SPM (FSL defaults to .nii.gz)
fieldNii = fullfile(funcDir, sprintf('topup_field_task-%s.nii', taskLabel));
fieldNiiGz = [fieldNii '.gz'];
cmd = sprintf('fslmaths %s %s -odt float', fieldFile, fieldNiiGz);
run_shell(cmd);
% Decompress .nii.gz -> .nii
if isfile(fieldNiiGz)
    gunzip(fieldNiiGz);
    delete(fieldNiiGz);
end
assert(isfile(fieldNii), 'fslmaths output not found: %s', fieldNii);

% Read the field with SPM
Vfield = spm_vol(fieldNii);
fieldData = spm_read_vols(Vfield);

% Read EPI reference to get geometry (first volume only)
% epiRef may contain ',1' frame specifier; if not, spm_vol on 4D returns
% an array of structs — take only the first element.
epiPath = regexp(epiRef, '^[^,]+', 'match', 'once');
Vepi = spm_vol(epiPath);
if numel(Vepi) > 1
    Vepi = Vepi(1);
end

% Determine PE direction index and voxel size along that axis
peDir = CFG.TOPUP_PE_DIR_BOLD;
switch peDir
    case {'x', 'x-'}
        peDim = 1;
    case {'y', 'y-'}
        peDim = 2;
    case {'z', 'z-'}
        peDim = 3;
    otherwise
        error('Unknown PE direction: %s', peDir);
end
voxSize_PE = abs(Vepi.mat(peDim, peDim));

% Convert the topup field (Hz) to a voxel displacement map.
%
% SPM's VDM is in VOXELS: spm_uw_apply shifts each voxel by the VDM value
% along the phase-encode direction, in voxel units. field_Hz * readout_s is
% already that number, so no voxel-size factor belongs here. An earlier
% version multiplied by voxSize_PE, which over-corrected the distortion by
% the PE voxel size (2-3x for a typical EPI).
readout_sec = CFG.TOPUP_READOUT_SEC;
vdmData = fieldData * readout_sec;

% Sign. topup corrects an image labelled +y by sampling it at
% y + field*readout, and Realign & Unwarp samples at y + VDM (spm_uw_apply),
% so for a +y BOLD the VDM is field*readout as it stands. Labelling the BOLD
% y- negates topup's field, and this flip undoes that. Checked 2026-12-08 on
% BRACE sub-01s13: y + field*readout reproduces topup's own corrected image
% at r = 0.993 inside the brain, y - field*readout at 0.35 (uncorrected 0.71).
if endsWith(peDir, '-')
    vdmData = -vdmData;
end

% Report the peak shift, so an implausible VDM is visible in the job log.
% A sane EPI distortion is a few voxels (BRACE: about 12 at most); tens of
% voxels means topup ran without regularisation (no --config). The readout
% time cannot cause it: topup's field scales with 1/readout, so it cancels.
fprintf('  VDM task-%s: peak shift %.2f voxels (= %.2f mm at %.2f mm PE voxel)\n', ...
    taskLabel, max(abs(vdmData(:))), max(abs(vdmData(:))) * voxSize_PE, voxSize_PE);

% Write VDM using field header (same geometry)
vdm_out = fullfile(funcDir, sprintf('vdm_task-%s.nii', taskLabel));
Vout = Vfield;
Vout.fname = vdm_out;
Vout.dt = [spm_type('float32') 0];
Vout.descrip = 'VDM from FSL topup';
spm_write_vol(Vout, vdmData);

% Clean up intermediate field file
if isfile(fieldNii), delete(fieldNii); end

end
