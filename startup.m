SHARED_PROJECT = '../MuNRG';
setenv('SHARED_PROJECT', SHARED_PROJECT);

% 1. Run the shared project's own startup first
MUNRG_SCRIPT_DIR = pwd;
setenv('MUNRG_SCRIPT_DIR', MUNRG_SCRIPT_DIR);
cd(SHARED_PROJECT);
run('startup');

% 2. Go back to script directory
MUNRG_SCRIPT_DIR = getenv('MUNRG_SCRIPT_DIR');
SHARED_PROJECT = getenv('SHARED_PROJECT');
cd(MUNRG_SCRIPT_DIR);

% 3. Add the full shared project tree
addpath(genpath(SHARED_PROJECT));
addpath(genpath('src'));

% 4. Add your own directory
addpath(pwd);   % or addpath(fileparts(mfilename('fullpath')))

