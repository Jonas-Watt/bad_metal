function trim_results(data_dir,nend,minsize)
% < Description >
%
% trim_results ([data_dir, nend, minsize])
%
% Removes the middle DMFT iterations from the hybridizations of every iteration
% (RhoV2_arr, RhoV2in) in bad_metal_dmft result files larger than minsize,
% keeping the first and last nend iterations (RhoV2in also keeps its last
% column, the starting point for 'init'). mus, nds, Zs, mueffs (one number per
% iteration) are kept in full. The kept iteration numbers are stored in
% RhoV2_iter; files that have it are not trimmed again. The struct S (the
% loaded 'init' file, with all its iterations) is removed; RhoV2in(:,1) keeps
% the starting hybridization. Files are rewritten in place.
% Needs QSpace on the path (run startup first), since the files contain QSpace
% objects.
%
% < Input >
% data_dir : [char] folder searched recursively for .mat files
%       (default: data/ in the repository)
% nend : [integer] iterations kept at each end (default: 5)
% minsize : [numeric] only files larger than this (in bytes) are trimmed
%       (default: 2 MB)

if nargin < 1 || isempty(data_dir), data_dir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'data'); end
if nargin < 2 || isempty(nend), nend = 5; end
if nargin < 3 || isempty(minsize), minsize = 2*2^20; end

files = dir(fullfile(data_dir,'**','*.mat'));
files = files([files.bytes] > minsize);
for k = 1:numel(files)
    f = fullfile(files(k).folder,files(k).name);
    R = load(f);
    changed = isfield(R,'S');
    if changed, R = rmfield(R,'S'); end           % loaded init file; RhoV2in(:,1) keeps what was used
    if isfield(R,'RhoV2_arr') && ~isfield(R,'RhoV2_iter') && size(R.RhoV2_arr,2) > 2*nend
        n = size(R.RhoV2_arr,2);
        keep = [1:nend, n-nend+1:n];
        R.RhoV2_iter = keep;
        R.RhoV2_arr = R.RhoV2_arr(:,keep);
        R.RhoV2in = R.RhoV2in(:,unique([keep(keep < size(R.RhoV2in,2)), size(R.RhoV2in,2)]));
        changed = true;
    end
    if ~changed, continue; end
    tmp = [f(1:end-4),'_trim_tmp.mat'];
    save(tmp,'-struct','R','-v7.3');
    movefile(tmp,f,'f');
    fprintf('%s: %.1f -> %.1f MB\n', files(k).name, files(k).bytes/2^20, dir(f).bytes/2^20);
end
end
