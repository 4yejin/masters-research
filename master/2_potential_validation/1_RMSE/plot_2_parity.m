%% HDNNP Parity Plots
% Compares DFT and HDNNP predictions for energy, force, and stress.
% Calculates RMSE, MAE, and R2 for the validation dataset.

clear; clc; close all;

%% ===== 1. File paths =====
data_dir = 'Z:/parity_plot/';
base_name = 'fig3_4_1_b_hdnnp_parity_plot';

%% ===== 2. Load data =====
N_train = readmatrix(fullfile(data_dir, 'test_result_train_N.csv'));
N_valid = readmatrix(fullfile(data_dir, 'test_result_valid_N.csv'));

N_train = N_train(:);
N_valid = N_valid(:);

assert(all(isfinite(N_train) & N_train > 0), 'Invalid training atom counts.');
assert(all(isfinite(N_valid) & N_valid > 0), 'Invalid validation atom counts.');

% Energy (eV/atom)
E_dft_train = readmatrix(fullfile(data_dir, 'test_result_train_DFT_E.csv'));
E_nnp_train = readmatrix(fullfile(data_dir, 'test_result_train_NN_E.csv'));
E_dft_valid = readmatrix(fullfile(data_dir, 'test_result_valid_DFT_E.csv'));
E_nnp_valid = readmatrix(fullfile(data_dir, 'test_result_valid_NN_E.csv'));

E_dft_train = E_dft_train(:);
E_nnp_train = E_nnp_train(:);
E_dft_valid = E_dft_valid(:);
E_nnp_valid = E_nnp_valid(:);

assert(numel(E_dft_train)==numel(N_train) && numel(E_nnp_train)==numel(N_train), 'Training energy size mismatch.');
assert(numel(E_dft_valid)==numel(N_valid) && numel(E_nnp_valid)==numel(N_valid), 'Validation energy size mismatch.');

E_dft_train = E_dft_train ./ N_train;
E_nnp_train = E_nnp_train ./ N_train;
E_dft_valid = E_dft_valid ./ N_valid;
E_nnp_valid = E_nnp_valid ./ N_valid;

% Force (eV/Å)
F_dft_train = readmatrix(fullfile(data_dir, 'test_result_train_DFT_F.csv'));
F_nnp_train = readmatrix(fullfile(data_dir, 'test_result_train_NN_F.csv'));
F_dft_valid = readmatrix(fullfile(data_dir, 'test_result_valid_DFT_F.csv'));
F_nnp_valid = readmatrix(fullfile(data_dir, 'test_result_valid_NN_F.csv'));

% Stress (kbar)
S_dft_train = readmatrix(fullfile(data_dir, 'test_result_train_DFT_S.csv'));
S_nnp_train = readmatrix(fullfile(data_dir, 'test_result_train_NN_S.csv'));
S_dft_valid = readmatrix(fullfile(data_dir, 'test_result_valid_DFT_S.csv'));
S_nnp_valid = readmatrix(fullfile(data_dir, 'test_result_valid_NN_S.csv'));

%% ===== 3. Convert to column vectors =====
F_dft_train = F_dft_train(:);
F_nnp_train = F_nnp_train(:);
F_dft_valid = F_dft_valid(:);
F_nnp_valid = F_nnp_valid(:);

S_dft_train = S_dft_train(:);
S_nnp_train = S_nnp_train(:);
S_dft_valid = S_dft_valid(:);
S_nnp_valid = S_nnp_valid(:);

%% ===== 4. Validate data =====
check_pair(E_dft_train, E_nnp_train, 'Energy training');
check_pair(E_dft_valid, E_nnp_valid, 'Energy validation');
check_pair(F_dft_train, F_nnp_train, 'Force training');
check_pair(F_dft_valid, F_nnp_valid, 'Force validation');
check_pair(S_dft_train, S_nnp_train, 'Stress training');
check_pair(S_dft_valid, S_nnp_valid, 'Stress validation');

%% ===== 5. Figure settings =====
fontName = 'Times New Roman';
labelSize = 13;
tickSize = 10.5;
panelSize = 12;
legendSize = 9;

axisWidth = 1.2;
lineWidth = 1.3;
marker_size = 18;

train_color = [0.60 0.60 0.60];
valid_color = [0.85 0.20 0.20];
train_alpha = 0.45;
valid_alpha = 0.60;

%% ===== 6. Create figure and fixed axes =====
fig = figure('Color','w', 'Units','centimeters', 'Position',[2 2 24 8.5]);

ax = gobjects(1,3);

ax(1) = axes('Parent',fig, 'Position',[0.08 0.18 0.25 0.70]);
ax(2) = axes('Parent',fig, 'Position',[0.39 0.18 0.25 0.70]);
ax(3) = axes('Parent',fig, 'Position',[0.70 0.18 0.25 0.70]);

%% ===== 7. Plot data =====
panelLabels = {'(a)', '(b)', '(c)'};

xLabels = {'DFT Energy (eV/atom)', 'DFT Force (eV/Å)', 'DFT Stress (kbar)'};
yLabels = {'HDNNP Energy (eV/atom)', 'HDNNP Force (eV/Å)', 'HDNNP Stress (kbar)'};

DFT_train = {E_dft_train, F_dft_train, S_dft_train};
NNP_train = {E_nnp_train, F_nnp_train, S_nnp_train};
DFT_valid = {E_dft_valid, F_dft_valid, S_dft_valid};
NNP_valid = {E_nnp_valid, F_nnp_valid, S_nnp_valid};

for k = 1:3

    axk = ax(k);
    hold(axk, 'on');

    h1 = scatter(axk, DFT_train{k}, NNP_train{k}, marker_size, train_color, 'filled', ...
        'MarkerFaceAlpha',train_alpha, 'MarkerEdgeAlpha',train_alpha);

    h2 = scatter(axk, DFT_valid{k}, NNP_valid{k}, marker_size, valid_color, 'filled', ...
        'MarkerFaceAlpha',valid_alpha, 'MarkerEdgeAlpha',valid_alpha);

    all_values = [DFT_train{k}; NNP_train{k}; DFT_valid{k}; NNP_valid{k}];
    vmin = min(all_values);
    vmax = max(all_values);
    margin = 0.03*(vmax-vmin);

    if margin == 0
        margin = max(abs(vmin)*0.03, 1e-6);
    end

    limits = [vmin-margin, vmax+margin];

    h3 = plot(axk, limits, limits, 'k--', 'LineWidth',lineWidth);

    xlim(axk, limits);
    ylim(axk, limits);

    pbaspect(axk, [1 1 1]);
    daspect(axk, [1 1 1]);

    xlabel(axk, xLabels{k}, 'Interpreter','none', 'FontName',fontName, 'FontSize',labelSize);
    ylabel(axk, yLabels{k}, 'Interpreter','none', 'FontName',fontName, 'FontSize',labelSize);

    set(axk, 'FontName',fontName, 'FontSize',tickSize, 'LineWidth',axisWidth, ...
        'TickDir','in', 'Box','on', 'XScale','linear', 'YScale','linear');

    grid(axk, 'off');

    text(axk, -0.145, 1.07, panelLabels{k}, 'Units','normalized', ...
        'FontName',fontName, 'FontSize',panelSize, 'FontWeight','bold', ...
        'HorizontalAlignment','right', 'VerticalAlignment','top', ...
        'Interpreter','none', 'Clipping','off');

    if k == 1
        legend(axk, [h1 h2 h3], {'Training','Validation','Ideal agreement'}, ...
            'Location','northwest', 'FontName',fontName, ...
            'FontSize',legendSize, 'Box','off');
    end

end

%% ===== 8. Quantitative metrics: Validation set =====
disp(' ');
disp('=== HDNNP Model Performance (Validation Set) ===');

[rmse_E, mae_E, R2_E] = calculate_metrics(E_dft_valid, E_nnp_valid);
[rmse_F, mae_F, R2_F] = calculate_metrics(F_dft_valid, F_nnp_valid);
[rmse_S, mae_S, R2_S] = calculate_metrics(S_dft_valid, S_nnp_valid);

rmse_E = rmse_E*1000;
mae_E = mae_E*1000;

fprintf('(a) Energy : RMSE = %.4f meV/atom, MAE = %.4f meV/atom, R^2 = %.5f\n', rmse_E, mae_E, R2_E);
fprintf('(b) Force  : RMSE = %.5f eV/Å, MAE = %.5f eV/Å, R^2 = %.5f\n', rmse_F, mae_F, R2_F);
fprintf('(c) Stress : RMSE = %.4f kbar, MAE = %.4f kbar, R^2 = %.5f\n', rmse_S, mae_S, R2_S);

disp('================================================');

%% ===== 9. Export =====
exportgraphics(fig, ['save/' base_name '.pdf'], 'ContentType','vector');
exportgraphics(fig, ['save/' base_name '_600dpi.png'], 'Resolution',600);

%% ===== Local functions =====
function check_pair(dft, nnp, name)
    assert(numel(dft)==numel(nnp), '%s: DFT and HDNNP data sizes differ.', name);
    assert(~isempty(dft), '%s: Data array is empty.', name);
    assert(all(isfinite(dft)) && all(isfinite(nnp)), '%s: NaN or Inf detected.', name);
end

function [rmse, mae, R2] = calculate_metrics(dft, nnp)
    dft = dft(:);
    nnp = nnp(:);
    err = dft - nnp;

    rmse = sqrt(mean(err.^2));
    mae = mean(abs(err));

    ss_res = sum(err.^2);
    ss_tot = sum((dft-mean(dft)).^2);

    if ss_tot == 0
        R2 = NaN;
    else
        R2 = 1 - ss_res/ss_tot;
    end
end