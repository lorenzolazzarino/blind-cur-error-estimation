% blindCUR_for_bs.m
%
% Single-dataset version of blindCUR_experiment.m for exporting the inputs
% needed by the Julia bootstrap experiment.
%
% It writes, for each CUR configuration:
%   - err_CUR.csv             true CUR Frobenius error
%   - tmiCURr.csv             all trial estimates
%   - residual_col_norms.csv  one scaled residual norm per probe column
%   - parameters.md           experiment metadata

clc
clear

%% Input
extra = 2;
ntrial = 100;
p_values = [0.02:0.01:0.09, 0.1:0.02:0.30];

% Select exactly one dataset here.
dataset_number = 7;

%% Available datasets
data_names = ["i14-331373_xanes_autoprocessing0"; ...
    "i14-331674_xanes_autoprocessing0"; ...
    "i14-329331_xanes_autoprocessing0"; ...
    "i14_188323_188677stack_completion"; ...
    "DS4_100"; "DS5_100"; "DS1"; "DS2"; "DS3"; ...
    "i14-308240_308489aligned"; "i14-308240_308590aligned"];

data_name = data_names(dataset_number);

if dataset_number < 10
    post_edge_energy = 7.2e3; %#ok<NASGU>
else
    post_edge_energy = 8.52e3; %#ok<NASGU>
end

%% Load and prepare data
hdf2data(char(append(data_name, '.hdf5')))
load(char(append(data_name, '.mat')))

nE = length(energy);
nY = length(y);
nX = length(x);
totalmeasurements = nE * nX * nY;

A = reshape(data, nE, []);
normA = norm(A);
A = A / normA;

if any(A < 0, 'all')
    A(A < 0) = 0;
end

if energy(1) > energy(end)
    energy = fliplr(energy')';
    A = fliplr(A')';
elseif data_name == "DS2"
    A = fliplr(A')';
end

Afull = A;
[m, n] = size(Afull);
S = svd(Afull);

% Load true spectra used by dataAwareSampling.
if dataset_number == 10
    load('muTrueNi.mat')
    muTrue = muTrueNi;
else
    load_true_spectra
    energies_full = fe_spectra_full_table.Energy;
    muTrue_full = [fe_spectra_full_table.Hematite, ...
                   fe_spectra_full_table.Magnetite];

    D = abs(energy(:) - energies_full(:).');
    result = sortrows(matchpairs(D, 10 * max(D(:))), 1);
    muTrue = muTrue_full(result(:, 2), :);
    muTrue(muTrue < 0) = 0;
end

%% Storage
nP = numel(p_values);
p_actual_vec = nan(nP, 1);
resmatF = nan(nP, 1);
spect = nan(nP, 1);
tmiCURr = nan(ntrial, nP);

% The number of probe columns can vary with p, so use a cell array.
residual_records = cell(nP, 1);
rank_I = nan(nP, 1);
rank_J = nan(nP, 1);
s =[]

%% CUR experiment
for kk = 1:nP
    p = p_values(kk)

    maxEnergies = ceil(nY * nE * p / (nY + nE));
    fullscans = maxEnergies * nX * nY;
    numrows_perenergy = floor((p * totalmeasurements - fullscans) / ...
        ((nE - maxEnergies) * nX));

    if numrows_perenergy < 1
        maxEnergies = floor(nY * nE * p / (nY + nE));
        fullscans = maxEnergies * nX * nY;
        numrows_perenergy = floor((p * totalmeasurements - fullscans) / ...
            ((nE - maxEnergies) * nX));
    end

    if numrows_perenergy <= 0 || maxEnergies <= 0
        warning('Skipping p=%g: invalid sampling dimensions.', p)
        continue
    end

    [~, Omega, pixel_curindices, energyindices, row_curindices] = ...
        dataAwareSampling(Afull, p, maxEnergies, numrows_perenergy, ...
        nE, nX, nY, energy, muTrue, "CUR");

    p_actual_vec(kk) = nnz(Omega) / numel(Omega);

    C = Afull(:, pixel_curindices);
    R = Afull(energyindices, :);
    Up = Afull(energyindices, pixel_curindices);

    s = [s min(length(energyindices),length(pixel_curindices))];
    [QU, RU] = qr(Up, 'econ');
    A_complete = (C / RU) * (QU' * R);

    % True CUR error and optimal singular-value reference.
    resmatF(kk) = norm(A_complete - Afull, 'fro');
    spect(kk) = S(kk + 1);

    pixellabels = reshape(1:(nX * nY), nY, nX);
    q = numel(pixel_curindices);
    rank_I(kk) = numel(energyindices);
    rank_J(kk) = q;
    notI = setdiff(1:m, energyindices);

    for ii = 1:ntrial
        % The current imaging experiment probes complete spatial rows.
        remaining_rows = setdiff(1:nY, row_curindices);
        idx = randperm(numel(remaining_rows), extra);
        Jplus = reshape(pixellabels(remaining_rows(idx), :), 1, []);
        Cplus = Afull(:, Jplus);

        Est_CURr = (C(notI, :) / RU) * QU' * Cplus(energyindices, :);
        residual = Cplus(notI, :) - Est_CURr;

        % This is the imaging analogue of tmi-cur-r.jl. The unobserved
        % spatial columns determine the sampling weight.
        weight = (n - q) / numel(Jplus);
        tmiCURr(ii, kk) = sqrt(weight) * norm(residual, 'fro');

        if ii == 1
            % One scaled residual norm for every probe column. This is the
            % vector that Bootstrap.jl will resample.
            residual_records{kk} = sqrt(n - q) .* vecnorm(residual, 2, 1);
        end
    end
end

%% Export to the Julia bootstrap input directory
% Written next to this repository's data folder: data/spectro-<dataset>
out_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'data', ['spectro-' char(data_name)]);

if ~exist(out_dir, 'dir')
    mkdir(out_dir)
end

valid = find(~cellfun(@isempty, residual_records));
s_labels = arrayfun(@(k) sprintf('s=%d', rank_I(k)), valid, ...
    'UniformOutput', false);

% True CUR error: one row, one value per valid configuration.
fid = fopen(fullfile(out_dir, 'err_CUR.csv'), 'w');
fprintf(fid, '%s\n', strjoin(s_labels, ','));
fprintf(fid, '%s\n', strjoin(arrayfun(@(k) sprintf('%.17g', resmatF(k)), ...
    valid, 'UniformOutput', false), ','));
fclose(fid);

% Estimates: rows are realizations, columns are configurations.
fid = fopen(fullfile(out_dir, 'tmiCURr.csv'), 'w');
fprintf(fid, 'rlzn,%s\n', strjoin(s_labels, ','));
for ii = 1:ntrial
    values = arrayfun(@(k) sprintf('%.17g', tmiCURr(ii, k)), ...
        valid, 'UniformOutput', false);
    fprintf(fid, 'rlzn_%d,%s\n', ii, strjoin(values, ','));
end
fclose(fid);

% Residual norms: long format handles different numbers of probe columns.
fid = fopen(fullfile(out_dir, 'residual_col_norms.csv'), 'w');
fprintf(fid, 'config,s,s_I,s_J,p_requested,p_actual,probe,residual_norm\n');
for kk = valid'
    values = residual_records{kk};
    for jj = 1:numel(values)
        fprintf(fid, '%d,%d,%d,%d,%.17g,%.17g,%d,%.17g\n', ...
            kk, rank_I(kk), rank_I(kk), rank_J(kk), p_values(kk), ...
            p_actual_vec(kk), jj, values(jj));
    end
end
fclose(fid);

% Metadata for reproducibility and for interpreting rectangular CUR ranks.
fid = fopen(fullfile(out_dir, 'parameters.md'), 'w');
fprintf(fid, '# Spectromicroscopy bootstrap input\n\n');
fprintf(fid, '- Dataset: %s\n', char(data_name));
fprintf(fid, '- Dataset number: %d\n', dataset_number);
fprintf(fid, '- Number of trials: %d\n', ntrial);
fprintf(fid, '- Extra spatial rows per trial: %d\n', extra);
fprintf(fid, '- Requested sampling fractions: [%s]\n', num2str(p_values, '%.2f '));
fprintf(fid, '- Residual scale: sqrt(n - number of CUR spatial columns)\n');
fprintf(fid, '- Note: s_I and s_J are saved separately because the imaging CUR\n');
fprintf(fid, '  matrix is generally rectangular.\n');
fclose(fid);

fprintf('Bootstrap input written to: %s\n', out_dir)
