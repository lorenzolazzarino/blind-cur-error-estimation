% Clear all variables except 'keepVar'
%clearvars -except dataset_number
clc,clear


%% Input
extra = 2;
ntrial = 100;
p_values = [0.02:0.01:0.09, 0.1:0.02:0.30];



colorvec = [0, 0.447, 0.741; 0.85, 0.325, 0.098; 0.929, 0.6940, 0.125; 0.4940 0.1840 0.5560; 0.4660 0.6740 0.1880];



%% Load data
% Load right dataset
data_names = ["i14-331373_xanes_autoprocessing0"; "i14-331674_xanes_autoprocessing0"; "i14-329331_xanes_autoprocessing0"; ...
    "i14_188323_188677stack_completion"; "DS4_100"; "DS5_100"; ...
    "DS1"; "DS2"; "DS3"; ...U = pinv(W);
    "i14-308240_308489aligned"; "i14-308240_308590aligned"];
title_names = ["DS10"; "DS6"; "DS7"; "dont use"; "DS4"; "DS5"; "DS1"; "DS2"; "DS3"; "DS8"; "DS9"];

data_number_list = [7 8];
for dd = 1:length(data_number_list)
    dataset_number = data_number_list(dd);
    data_name = data_names(dataset_number);
    
    % Post-edge energy
    if dataset_number < 10
        post_edge_energy = 7.2*1e3;
    else
        post_edge_energy = 8.52 * 1e3;
    end
    
    hdf2data(char(append(data_name, '.hdf5')))
    load(char(append(data_name, ".mat")))
    
    
    
    % Reshape
    nE = length(energy);
    nY = length(y);
    nX = length(x);
    
    totalmeasurements = nE * nX * nY;
    
    A = reshape(data, nE,[]);
    normA = norm(A); A = A/normA;
    normAfro = norm(A, 'fro');
    
    if sum(A < 0, 'all') > 0
        A(A<0) = 0;
    end
    
    
    % Order increasing energy
    if energy(1) > energy(end)
        energy = fliplr(energy')';
        A = fliplr(A')';
    elseif data_name == "DS2"
        A = fliplr(A')';
    end
    
    % Full data
    Afull = A;
    [m,n] = size(Afull);
    S = svd(Afull);
    % load true spectra
    if dataset_number == 10
        load('muTrueNi.mat')
        muTrue = muTrueNi;
        % muTrue = muTrue(energy_index);
    else
        % Load true spectra
        load_true_spectra
        energies_full = fe_spectra_full_table.Energy;
        muTrue_full = [ fe_spectra_full_table.Hematite  fe_spectra_full_table.Magnetite];
        muTrue_names = {"Hematite"; "Magnetite"};
        
        % Load muTrue for corresponding energies
        D=abs(energy(:)-energies_full(:).');
        result=sortrows(matchpairs(D,10*max(D(:))),1);
        
        muTrue = muTrue_full(result(:, 2), :);
        muTrue(muTrue<0) = 0;
    end
    
    %% CUR
    
    for kk = 1:length(p_values)
        p = p_values(kk)
        
        % Smarter sampling
        maxEnergies = ceil(nY * nE * p/(nY + nE));
        fullscans = maxEnergies * nX * nY;
        numrows_perenergy = floor((p * totalmeasurements - fullscans) / ((nE - maxEnergies) * nX));
        if numrows_perenergy < 1
            maxEnergies = floor(nY * nE * p/(nY + nE));
            fullscans = maxEnergies * nX * nY;
            numrows_perenergy = floor((p * totalmeasurements - fullscans) / ((nE - maxEnergies) * nX));
        end
        
        if numrows_perenergy>0 && maxEnergies > 0
            
            [~, Omega, pixel_curindices, energyindices, row_curindices] = dataAwareSampling(Afull, p, maxEnergies, numrows_perenergy, nE, nX, nY, energy, muTrue, "CUR");
            p_actual_vec(kk, dd) = nnz(Omega)/numel(Omega);
            
            C = Afull(:, pixel_curindices);
            R = Afull(energyindices, :);
            Up = Afull(energyindices, pixel_curindices);
            
            [QU,RU] = qr(Up, "econ");
            A_complete = (C/RU) * (QU' * R);
            
            resmatF(kk, dd) = norm(A_complete - Afull, 'fro');
            spect(kk,dd) = S(kk+1);
            
            pixellabels = reshape(1:(nX*nY), nY, nX);
            s = min(length(energyindices), length(pixel_curindices));
            for ii=1:ntrial
                remainingJ = setdiff(1:nY, row_curindices); % Choose new rows in the unfolding
                idx = randperm(length(remainingJ), extra); % Get the indeces
                Jplus = pixellabels(remainingJ(idx)', :); % Transform back the indices to indices of block of columns
                
                % remainingJ = setdiff(1:n, pixel_curindices); % Choose new rows in the unfolding
                % idx = randperm(length(remainingJ), extra); % Get the indeces
                % Jplus = remainingJ(idx); % Transform back the indices to indices of block of columns
                
                Cplus = Afull(:,Jplus);
                
                notI = setdiff(1:m,energyindices);
                Est_CURr = (C(notI,:)/RU)*QU'*Cplus(energyindices,:);
                weight = ((nX*nY) - length(pixel_curindices))/length(Jplus);
                tmiCURr(ii,kk,dd) = sqrt(weight)*norm(Cplus(notI,:) - Est_CURr);
                remainingI = setdiff(1:nE, energyindices);
                
                if ii == 1
                    for jj = 1:length(Jplus)
                        residual_col_norms(kk,jj) = sqrt((nX*nY) - length(pixel_curindices))*norm(Cplus(notI,:) - Est_CURr(:,jj));
                    end
                end
                % idxI = randperm(length(remainingI), extra);
                % Iplus = remainingI(idxI);
                
                % w = zeros(1,length(remainingI));
                %
                % for jj=1:length(remainingI)
                %     w(jj) = min(abs(remainingI(jj) - energyindices));
                % end
                %
                % for p = 1:extra
                %     idxI(p) = randsample(length(remainingI),1,true,w);
                %     w(idxI(p)) = 0;
                % end
                % Iplus = remainingI(idxI);
                %
                % % remainingJ = setdiff(1:n, pixel_curindices); % Choose new rows in the unfolding
                % % idx = randperm(length(remainingJ), extra); % Get the indeces
                % % Jplus = remainingJ(idx); % Transform back the indices to indices of block of columns
                %
                % Rplus = Afull(Iplus,:);
                %
                % notJ = setdiff(1:n,pixel_curindices);
                % Est_CURr = (Rplus(:,pixel_curindices)/RU)*QU'*R(:,notJ);
                % weight = (nE - length(energyindices))/extra;
                % tmiCURl(ii,kk,dd) = sqrt(weight)*norm(Rplus(:,notJ) - Est_CURr);
            end
        end
    end
    
    
    
    %% Plot
    
    figure(22)
    
    % Nested subplots within the first main subplot
    subplot(1, 2, dd);
    semilogy(p_actual_vec(:,dd), resmatF(:,dd), 'o-', "linewidth", 3, ...
        "markersize", 10, "color", colorvec(1,:)),
    hold on
    semilogy(p_actual_vec(:,dd), mean(tmiCURr(:,:,dd)), 'x--', "linewidth", 3, ...
        "markersize", 10, "color", colorvec(2,:)),
    %semilogy(p_actual_vec(:,dd), mean(tmiCURl(:,:,dd)), 'x--', "linewidth", 3, ...
    %           "markersize", 10, "color", colorvec(4,:)),
    semilogy(p_actual_vec(:,dd), spect(:,dd), 's--', "linewidth", 1, ...
        "markersize", 10, "color", colorvec(3,:)),
    legtext = ["CUR error"; "Estimate"; "Spectrum"];
    set(gca, 'fontsize', 15)
    xlabel("Undersampling ratio", "interpreter", "latex", "fontsize", 20)
    legend(legtext, ...
        "interpreter", "latex", "fontsize", 14)
    grid on
    sgtitle([data_name], "interpreter", 'latex', 'fontsize', 20)
    
    % Set x and y axis limits to the min and max of the data
    %xlim([min(p_actual_vec(:,dd)), max(p_actual_vec(:,dd))]);
    
end
%% ── Export results ────────────────────────────────────────────────────────
% Append this block at the end of the main script.
%
% Variables consumed (already in workspace after the main loop):
%   p_actual_vec   : (nP x nD)  actual undersampling ratio per p-value & dataset
%   resmatF        : (nP x nD)  CUR Frobenius error
%   spect          : (nP x nD)  singular value S(kk+1)
%   tmiCURl        : (ntrial x nP x nD)  per-trial estimator
%   p_values       : (1 x nP)   requested undersampling ratios
%   data_number_list, data_names, ntrial, extra
%
% Output: one folder per dataset named  quality-<dataset_name>/
%         each containing results.csv, summary.csv, parameters.md

nP = size(p_actual_vec, 1);
nD = length(data_number_list);

trial_headers = arrayfun(@(t) sprintf('trial_%d', t), 1:ntrial, 'UniformOutput', false);
col_names     = [{'variable', 'p_actual'}, trial_headers];

for dd = 1:nD
    
    ds_label = char(data_names(data_number_list(dd)));
    out_dir  = sprintf('quality-%s', ds_label);
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end
    
    % ── 1.  results.csv  ─────────────────────────────────────────────────
    % Columns: variable | p_actual | trial_1 … trial_ntrial
    fid = fopen(fullfile(out_dir, 'results.csv'), 'w');
    fprintf(fid, '%s\n', strjoin(col_names, ','));
    
    for kk = 1:nP
        
        % errCUR  (resmatF – scalar, replicated across trial columns)
        row_errCUR = repmat(resmatF(kk, dd), 1, ntrial);
        fprintf(fid, 'errCUR,%.6e,%s\n', p_actual_vec(kk,dd), ...
            strjoin(arrayfun(@(v) sprintf('%.6e',v), row_errCUR, 'UniformOutput',false), ','));
        
        % spect  (singular value – scalar, replicated across trial columns)
        row_spect = repmat(spect(kk, dd), 1, ntrial);
        fprintf(fid, 'spect,%.6e,%s\n', p_actual_vec(kk,dd), ...
            strjoin(arrayfun(@(v) sprintf('%.6e',v), row_spect, 'UniformOutput',false), ','));
        
        % tmiCURr  (ntrial values from the inner loop)
        row_tmi = tmiCURr(:, kk, dd)';
        fprintf(fid, 'tmiCURr,%.6e,%s\n', p_actual_vec(kk,dd), ...
            strjoin(arrayfun(@(v) sprintf('%.6e',v), row_tmi, 'UniformOutput',false), ','));
    end
    
    fclose(fid);
    fprintf('Written: %s/results.csv\n', out_dir);
    
    % ── 2.  summary.csv  ─────────────────────────────────────────────────
    % Columns: p_actual | errCUR | spect | tmiCURr_mean
    fid2 = fopen(fullfile(out_dir, 'summary.csv'), 'w');
    fprintf(fid2, 'p_actual,errCUR,spect,tmiCURl_mean\n');
    
    for kk = 1:nP
        fprintf(fid2, '%.6e,%.6e,%.6e,%.6e\n', ...
            p_actual_vec(kk, dd), ...
            resmatF(kk, dd), ...
            spect(kk, dd), ...
            mean(tmiCURr(:, kk, dd)));
    end
    
    fclose(fid2);
    fprintf('Written: %s/summary.csv\n', out_dir);
    
    % ── 3.  parameters.md  ───────────────────────────────────────────────
    fid3 = fopen(fullfile(out_dir, 'parameters.md'), 'w');
    fprintf(fid3, '# Experiment Parameters\n\n');
    fprintf(fid3, '- **Dataset**: %s\n', ds_label);
    fprintf(fid3, '- **p_values**: [%s]\n', num2str(p_values, '%.2f '));
    fprintf(fid3, '- **Number of trials**: %d\n', ntrial);
    fprintf(fid3, '- **Extra rows per trial**: %d\n', extra);
    fclose(fid3);
    fprintf('Written: %s/parameters.md\n', out_dir);
    
end
