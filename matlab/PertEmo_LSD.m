%% One Operator LSD analysis
% Commented edition of PertEmo_LSD.m
%
% PURPOSE
% Use one receptor-weighted perturbation of the AAL90 connectome Laplacian
% to calculate a turbulence profile and a harmonic-energy response, then
% select the single coupling used to compare both with LSD/placebo data.
%
% INPUTS (all distributed in data/)
%   data/sc90.mat                  The original sc90 array, extracted alone.
%   data/mean5HT2A_bindingaal.mat   The original supplied receptor file.
%   data/LSD_aal.mat                tc_aal, a 15x6 cell of 90x217 regional
%                                   time series, shared with permission.
%   The original LR_version_symm.m helper is included in this folder.
%   ONEOPERATOR_LSD_DATA may optionally point to another folder that
%   holds LSD_aal.mat.
%

clear all

%% Locate the public inputs and the user's existing private workflow
matlab_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(matlab_dir);
% Ensure the bundled original row-reordering helper is on the MATLAB path.
addpath(matlab_dir);
public_dir = fullfile(repo_dir, 'data');
private_dir = getenv('ONEOPERATOR_LSD_DATA');
if isempty(private_dir)
    private_dir = public_dir;
end
helper_dir = getenv('ONEOPERATOR_LSD_HELPERS');
if ~isempty(helper_dir)
    addpath(helper_dir);
end
% Also allow the existing helper to live beside the private functional file.
if exist(private_dir, 'dir') == 7
    addpath(private_dir);
end
if exist(fullfile(private_dir, 'LSD_aal.mat'), 'file') ~= 2
    error('OneOperator:MissingFunctionalInput', ...
        ['LSD_aal.mat was not found in data/. Check that the repository ', ...
         'was cloned completely, or set ONEOPERATOR_LSD_DATA to its folder.']);
end
if exist('LR_version_symm', 'file') == 0
    error('OneOperator:MissingOrderingHelper', ...
        ['The bundled matlab/LR_version_symm.m helper could not be found. ', ...
         'Check that the GitHub archive was extracted completely.']);
end

%% Analysis dimensions
% N is the AAL90 region count. NSUB retains the supplied script's loop bound.
% m sets the 35-mode window used in the harmonic-energy comparison.
N=90;
NSUB=15;
m=35;  % SPECTRAL TRUNCATION: Target window for the macroscale hierarchy

% Lower-triangle indices are retained from the original setup.
Isubdiag = find(tril(ones(N),-1));

%% Load and scale the structural connectome
% The public MAT file contains sc90. Remove self-connections, then divide every
% remaining weight by the largest weight to preserve the original scaling.
load(fullfile(public_dir, 'sc90.mat'), 'sc90');

C=sc90;
C=C-diag(diag(C));
C=C/max(max(C));

%% Load the receptor profile used by the original analysis
% Use column 1 of mean5HT2A_aalsymm and normalise it to a maximum of one.
% No reordering or averaging of the receptor file is added in this edition.
load(fullfile(public_dir, 'mean5HT2A_bindingaal.mat'), 'mean5HT2A_aalsymm');
Receptor=mean5HT2A_aalsymm(:,1)/max(mean5HT2A_aalsymm(:,1));

%% Load the functional input in its original format
% Preserve the native tc_aal cell selections and LR_version_symm calls.
% The supplied helper puts AAL row indices in the order
% [1,3,...,89,90,88,...,2] and leaves time columns untouched.
% The helper is shipped verbatim in matlab/LR_version_symm.m.
load(fullfile(private_dir, 'LSD_aal.mat'), 'tc_aal');

for nsub=1:NSUB
    data.placebo{nsub}=LR_version_symm(tc_aal{1,5});
    data.LSD{nsub}=LR_version_symm(tc_aal{1,2});
end

%% Baseline operator and harmonic basis
% Each column of Psi is a baseline harmonic. Mu_mat contains its eigenvalue.
% This baseline basis is shared by the two functional readouts.
% Compute baseline graph Laplacian and its harmonics
D = diag(sum(C, 2)); 
L = D - C;           
[Psi, Mu_mat] = eig(L);
mu_base = diag(Mu_mat);   

% Track Baseline Spectral Gap (Control Parameter)
g_baseline = mu_base(2) - mu_base(1);

%% Regional signal preprocessing
% TR is in seconds. Divide the passband edges by the Nyquist frequency for
% butter; filtfilt applies the filter forwards and backwards. Detrend each
% demeaned regional signal before obtaining its instantaneous Hilbert phase.
% The original sample selection 10:end-10 is retained for both conditions.
%%% Define Training and test data
TR=2.;  
fnq=1/(2*TR);                 
flp = 0.008;                    
fhi = 0.08;                    
Wn=[flp/fnq fhi/fnq];         
k=2;                          
[bfilt,afilt]=butter(k,Wn);   

for nsub=1:NSUB
    ts=data.placebo{nsub};
    clear signal_filt phase_baseline;
    for seed=1:N
        ts(seed,:)=detrend(ts(seed,:)-nanmean(ts(seed,:)));
        signal_filt(seed,:)=(filtfilt(bfilt,afilt,ts(seed,:)));
        phase_baseline(seed,:) = angle(hilbert(signal_filt(seed,:)));
    end
    phase_baseline=phase_baseline(:,10:end-10);

    clear signal_filt phase_altered;
    ts=data.LSD{nsub};
    for seed=1:N
        ts(seed,:)=detrend(ts(seed,:)-nanmean(ts(seed,:)));
        signal_filt(seed,:)=(filtfilt(bfilt,afilt,ts(seed,:)));
        phase_altered(seed,:) = angle(hilbert(signal_filt(seed,:)));
    end
    phase_altered=phase_altered(:,10:end-10);
end

%% Coupling and resolvent-scale grids
% alpha_range has 50 values. lambda_range has 30 equally spaced values.
% These are the exact search grids supplied with the analysis.
% Search space configuration
alpha_range = 0.0005:0.0005:0.025; 
lambda_range = linspace(0.05, 1.0, 30); 

% Convert phase to unit complex phasors, with regions in rows and time
% samples in columns. Both empirical readouts below use these phase fields.
X_base = exp(1i * phase_baseline);
X_alt  = exp(1i * phase_altered);

%% Empirical harmonic-energy change
% Project both condition fields into the same baseline harmonic basis,
% square the complex magnitudes, and average along the time dimension.
% The empirical change is always LSD minus placebo.
% 1. Empirical Energy Spectrum Shift
E_base_emp = mean(abs(Psi' * X_base).^2, 2);
E_alt_emp  = mean(abs(Psi' * X_alt).^2, 2);
delta_E_empirical = E_alt_emp - E_base_emp;

%% Empirical multiscale turbulence change
% At each lambda, use the baseline resolvent for both empirical conditions.
% R(:) pools all region-time samples before std is applied to the magnitude.
% This produces one turbulence value per scale and condition.
% 2. Empirical Turbulence Decay Profile
D_lambda_base = zeros(1, length(lambda_range));
D_lambda_alt  = zeros(1, length(lambda_range));
for idx = 1:length(lambda_range)
    lam = lambda_range(idx);
    Filter_base = inv(L + (lam^2) * eye(N)); 
    
    R_base = Filter_base * X_base;
    D_lambda_base(idx) = std(abs(R_base(:)));

    R_alt = Filter_base * X_alt;
    D_lambda_alt(idx) = std(abs(R_alt(:)));
end
delta_D_empirical = D_lambda_alt - D_lambda_base;

%% Storage for the common-coupling search
% Each row of a predicted profile corresponds to one alpha. Store both
% profile correlations and the lowest eigenvalue spacing at every alpha.
% Pre-allocate evaluation variables
delta_D_predicted = zeros(length(alpha_range), length(lambda_range));
delta_E_predicted = zeros(length(alpha_range), N);
g_perturbed_range = zeros(length(alpha_range), 1);
turbulence_correlation = zeros(length(alpha_range), 1);
energy_correlation = zeros(length(alpha_range), 1);

%% Apply the same diagonal perturbation to both forward calculations
% dV = -alpha*diag(Receptor) changes only the operator's diagonal in the
% regional basis. The receptor pattern stays fixed throughout the search.
nn = 1;
for alpha = alpha_range
    % Core Agonist Perturbation 
    dV = -alpha * diag(Receptor);
    L_perturbed = L + dV;

    % Exact eigendecomposition is used here to track the perturbed spacing.
    % The energy prediction further below instead uses first-order shifts.
    % Track exact structural eigenvalues
    [~, Mu_pred_mat] = eig(L_perturbed);
    mu_pred = diag(Mu_pred_mat);
    
    mu_pred_sorted = sort(mu_pred, 'ascend');
    mu_base_sorted = sort(mu_base, 'ascend');
    
    % Track the Perturbed Spectral Gap modification
    g_perturbed_range(nn) = mu_pred_sorted(2) - mu_pred_sorted(1);

    %% ========================================================================
    %% PROOF 1: TURBULENCE SCALE DECAY SHAPE MATCHING
    %% ========================================================================
    % Keep the placebo field fixed and change the resolvent. Subtract the
    % baseline turbulence profile to obtain the predicted response at alpha.
    D_lambda_pred = zeros(1, length(lambda_range));
    for idx = 1:length(lambda_range)
        lam = lambda_range(idx);
        Filter_pred = inv(L_perturbed + (lam^2) * eye(N));
        
        R_pred = Filter_pred * X_base; 
        D_lambda_pred(idx) = std(abs(R_pred(:)));
    end
    delta_D_predicted(nn,:) = D_lambda_pred - D_lambda_base;

    % Shape correlation
    R_turb = corrcoef(delta_D_empirical, delta_D_predicted(nn,:));
    turbulence_correlation(nn) = R_turb(1, 2);

    %% ========================================================================
    %% INTEGRATED POINT 1: RAYLEIGH-SCHRÖDINGER SPECTRUM PERTURBATION PROOF
    %% Direct projection-level mapping: \delta\mu_k = \langle\psi_k, \delta V \psi_k\rangle
    %% ========================================================================
    % The overlap of each baseline harmonic with dV gives its first-order
    % eigenvalue shift. No perturbed eigenvectors enter this calculation.
    delta_mu_predicted = zeros(N, 1);
    for k = 1:N
        % Measure first-order expectation value of the Receptor perturbation
        delta_mu_predicted(k) = Psi(:,k)' * dV * Psi(:,k);
    end
    
    % Thermodynamic inversion maps spectral shift back onto expected energy distributions
    % Retain the original first-mode regularisation before reciprocal
    % eigenvalue weights are formed. Apply the corresponding rule again
    % after adding the predicted eigenvalue shifts.
    mu_base_sorted(1) = max(mu_base_sorted(2)*0.1, 1e-4);
    mu_pred_approx = mu_base_sorted + delta_mu_predicted; 
    mu_pred_approx(1) = max(mu_pred_approx(2)*0.1, 1e-4);
    
    % This difference of reciprocal weights is the model energy profile.
    % Compare its first m entries with the empirical energy-change profile.
    pred_energy_shift = (1 ./ mu_pred_approx) - (1 ./ mu_base_sorted);
    delta_E_predicted(nn, :) = pred_energy_shift;

    % Evaluate predictive alignment strictly inside the macroscale harmonic window (1:m)
    R_energy = corrcoef(delta_E_empirical(1:m), delta_E_predicted(nn, 1:m));
    energy_correlation(nn) = R_energy(1,2);

    nn = nn + 1;
end

%% ========================================================================
%% THE UNIFIED OPTIMIZATION PARADIGM
%% ========================================================================
%% Select one coupling from the two response-profile correlations
% Retain the supplied objective, the product of the two Pearson correlations.
% unified_index selects the same alpha for both displayed predictions.
joint_cost_function = turbulence_correlation .* energy_correlation;
[~, unified_index] = max(joint_cost_function, [], 'omitnan');
unified_alpha = alpha_range(unified_index);
unified_g = g_perturbed_range(unified_index);

fprintf('=== GLOBALLY UNIFIED PERTURBATIVE PROOF ===\n');
fprintf('Single Unified Alpha Found: %.4f\n', unified_alpha);
fprintf('Proof 1: Turbulence Profile Correlation (R): %.4f\n', turbulence_correlation(unified_index));
fprintf('Proof 2: Rayleigh-Schrödinger Fingerprint (R, 1:%d): %.4f\n', m, energy_correlation(unified_index));
fprintf('\n=== INTEGRATED POINT 2: CONTROL PARAMETER ANALYSIS ===\n');
fprintf('Baseline Spectral Gap (g): %.4f\n', g_baseline);
fprintf('Perturbed Spectral Gap (g_perturbed): %.4f\n', unified_g);
% BUG FIX: Double backslash escape sequence preserves the print instruction string
fprintf('Absolute Gap Modification (\\Delta g): %.4f\n', unified_g - g_baseline);

%% ========================================================================
%% VISUALIZATION BLOCK (WITH Z-SCORING AND TIGHT WINDOW BOUNDING)
%% ========================================================================
%% Display the two comparisons
% The original plots standardise each profile independently for display.
% Plotting does not change the profiles used to select the common coupling.
figure('Position', [100, 100, 1200, 500], 'Color', 'w');

% Plot 1: Turbulence Scale Decay Matching
subplot(1, 2, 1);
plot(lambda_range, zscore(delta_D_empirical), 'k-o', 'LineWidth', 2, 'MarkerFaceColor', 'k', 'DisplayName', 'Empirical \Delta D_\lambda (Z-scored)');
hold on;
plot(lambda_range, zscore(delta_D_predicted(unified_index,:)), 'r--x', 'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'Predicted \Delta D_\lambda (Z-scored)');
xlabel('Spatial Scale Parameter (\lambda)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Relative Turbulence Shift', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Proof 1: Turbulence Profile Decay (\\alpha = %.4f, R = %.4f)', unified_alpha, turbulence_correlation(unified_index)), 'FontSize', 11);
legend('Location', 'best', 'FontSize', 10); 
grid on;
set(gca, 'LineWidth', 1.2, 'FontSize', 11);

% Plot 2: Rayleigh-Schrödinger Structural Energy Fingerprint Window
subplot(1, 2, 2);
plot(1:m, zscore(delta_E_empirical(1:m)), 'b-', 'LineWidth', 2, 'DisplayName', 'Empirical \Delta Energy (Z-scored)');
hold on;
plot(1:m, zscore(delta_E_predicted(unified_index, 1:m)), 'r--', 'LineWidth', 2, 'DisplayName', 'Predicted \Delta Energy (Rayleigh-Schrödinger)');
xlabel(sprintf('Harmonic Mode Number (m = 1 to %d)', m), 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Relative Energy Shift Magnitude', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Proof 2: Rayleigh-Schrödinger Fingerprint (\\alpha = %.4f, R = %.4f)', unified_alpha, energy_correlation(unified_index)), 'FontSize', 11);
legend('Location', 'best', 'FontSize', 10); 
grid on;
xlim([1 m]); % Tight horizontal window bounding over macroscale modes
set(gca, 'LineWidth', 1.2, 'FontSize', 11);
