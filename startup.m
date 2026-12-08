% STARTUP  Configure MATLAB search paths for the LDPC comparative study repository.
% Automatically runs when MATLAB starts in the repository root, or call `startup`.

rootDir = fileparts(mfilename('fullpath'));

addpath(genpath(fullfile(rootDir, 'src')));
addpath(genpath(fullfile(rootDir, 'scripts')));
addpath(genpath(fullfile(rootDir, 'tests')));
addpath(genpath(fullfile(rootDir, 'data')));

fprintf('LDPC Decoding & Scheduling repository paths initialized.\n');
fprintf('Run `smoke_test` or `test_encoders` to verify setup.\n');
