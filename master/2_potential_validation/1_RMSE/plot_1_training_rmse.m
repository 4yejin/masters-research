%% HDNNP Training Convergence
% Plots training and validation RMSE for energy, force, and stress.
% Input: LOG_ver1.txt (SIMPLE-NN training log)

clear; clc; close all;

%% ===== Load data =====
data = readmatrix("LOG_ver1.txt");
assert(size(data,2) >= 17, 'Input file must contain at least 17 columns.');

% Epoch
epoch = data(:,2);

% RMSE
E_train = data(:,6);
E_val   = data(:,7);

F_train = data(:,11);
F_val   = data(:,12);

S_train = data(:,16);
S_val   = data(:,17);

% Remove invalid rows
valid = all(isfinite([epoch, E_train, E_val, F_train, F_val, S_train, S_val]), 2);

epoch   = epoch(valid);
E_train = E_train(valid);
E_val   = E_val(valid);
F_train = F_train(valid);
F_val   = F_val(valid);
S_train = S_train(valid);
S_val   = S_val(valid);

assert(~isempty(epoch), 'No valid data found.');

% Sort by epoch
[epoch, idx] = sort(epoch);
E_train = E_train(idx);
E_val   = E_val(idx);
F_train = F_train(idx);
F_val   = F_val(idx);
S_train = S_train(idx);
S_val   = S_val(idx);

%% ===== Figure settings =====
fontName   = 'Times New Roman';
labelSize  = 12;
tickSize   = 10;
legendSize = 9;
panelSize  = 12;
lineWidth  = 1.6;
axisWidth  = 1.2;

colorTrain = [0.0000 0.4470 0.7410];
colorVal   = [0.8500 0.3250 0.0980];

%% ===== Create figure =====
fig = figure('Color','w', 'Units','centimeters', 'Position',[3 3 24 7.0]);

t = tiledlayout(1,3, 'TileSpacing','compact', 'Padding','loose');

panelLabels = {'(a)', '(b)', '(c)'};

yLabels = {'Energy RMSE (eV/atom)', 'Force RMSE (eV/Å)', 'Stress RMSE (kbar)'};

trainData = {E_train, F_train, S_train};
valData   = {E_val, F_val, S_val};

%% ===== Plot =====
for k = 1:3

    ax = nexttile;
    hold(ax, 'on');

    % Training and validation curves
    plot(ax, epoch, trainData{k}, '-', 'Color',colorTrain, 'LineWidth',lineWidth);
    plot(ax, epoch, valData{k}, '--', 'Color',colorVal, 'LineWidth',lineWidth);

    % Axis labels
    xlabel(ax, 'Epoch', 'FontName',fontName, 'FontSize',labelSize, 'Interpreter','none');
    ylabel(ax, yLabels{k}, 'FontName',fontName, 'FontSize',labelSize, 'Interpreter','none');

    % Axis appearance
    set(ax, 'XScale','linear', 'YScale','linear', ...
        'FontName',fontName, 'FontSize',tickSize, ...
        'LineWidth',axisWidth, 'TickDir','in', 'Box','on');

    xlim(ax, [0 max(epoch)]);
    xticks(ax, 0:200:max(epoch));

    % Y-axis range
    ymax = max([trainData{k}; valData{k}]);

    if ymax > 0
        ylim(ax, [0 ymax*1.05]);
    else
        ylim(ax, [0 1]);
    end

    % Panel labels
    text(ax, -0.145, 1.07, panelLabels{k}, 'Units','normalized', ...
        'FontName',fontName, 'FontSize',panelSize, ...
        'FontWeight','bold', 'HorizontalAlignment','right', ...
        'VerticalAlignment','top', 'Interpreter','none', 'Clipping','off');

    % Legend only in panel (a)
    if k == 1
        legend(ax, {'Training','Validation'}, 'Location','northeast', ...
            'FontName',fontName, 'FontSize',legendSize, 'Box','off');
    end

    grid(ax, 'off');

end

%% ===== Export =====
exportgraphics(fig, 'save/fig2_4_1_a_HDNNP_Training_RMSE.pdf', 'ContentType','vector');
exportgraphics(fig, 'save/fig2_4_1_a_HDNNP_Training_RMSE_600dpi.png', 'Resolution',600);