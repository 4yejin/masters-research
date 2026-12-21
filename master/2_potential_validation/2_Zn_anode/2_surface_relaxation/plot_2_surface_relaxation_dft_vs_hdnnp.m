%% Zn(0001) Surface Relaxation - DFT vs HDNNP
% Compares interlayer relaxation obtained from DFT
% and HDNNP calculations for a 16-layer surface model.

%% =========================================================
clear; close all; clc;

atomsPerLayer = 25;

%% =========================================================
% 1. File paths
%% =========================================================

% ----- DFT bulk -----
DFT_bulk_file = ...
    "Z:/4_SIMPLE_NN/7_final_ver_1/2_Znmetal/0_4_interlayer_spacing_optim/1_bulk/CONTCAR";

% ----- DFT surface -----
% CONTCAR 대신 XDATCAR 마지막 configuration 사용
DFT_surface_file = ...
    "Z:/4_SIMPLE_NN/7_final_ver_1/2_Znmetal/0_4_interlayer_spacing_optim/5_more_fix/verification/XDATCAR";

% ----- HDNNP bulk: 16 layers -----
HDNNP_bulk_file = ...
    "Z:/4_SIMPLE_NN/7_final_ver_1/2_Znmetal/4_interlayer_spacing_optim/3_bulk_16/finaldata";

% ----- HDNNP surface: 16 layers -----
HDNNP_surface_file = ...
    "Z:/4_SIMPLE_NN/7_final_ver_1/2_Znmetal/4_interlayer_spacing_optim/6_surface_16_bottom_6_fix/finaldata";

%% =========================================================
% 2. Bulk reference range
%% =========================================================
% []이면 bulk spacing의 중앙 25-75% 구간을 자동 평균
ref16 = [];

%% =========================================================
% 3. Read z coordinates
%% =========================================================
z_DFT_bulk     = read_z_vasp(DFT_bulk_file);
z_DFT_surface  = read_z_xdatcar_last(DFT_surface_file);

z_HDNNP_bulk    = read_z_lammps_data(HDNNP_bulk_file);
z_HDNNP_surface = read_z_lammps_data(HDNNP_surface_file);

%% =========================================================
% 4. Interlayer spacing
%% =========================================================
d_DFT_bulk     = get_spacing(z_DFT_bulk, atomsPerLayer);
d_DFT_surface  = get_spacing(z_DFT_surface, atomsPerLayer);

d_HDNNP_bulk    = get_spacing(z_HDNNP_bulk, atomsPerLayer);
d_HDNNP_surface = get_spacing(z_HDNNP_surface, atomsPerLayer);

%% =========================================================
% 5. Surface relaxation relative to each bulk reference
%
% Delta(i,i+1) =
% (d_surface(i,i+1) - d_bulk) / d_bulk * 100
%% =========================================================
[rel_DFT, ref_DFT] = calc_relax(d_DFT_surface, d_DFT_bulk, ref16);
[rel_HDNNP, ref_HDNNP] = calc_relax(d_HDNNP_surface, d_HDNNP_bulk, ref16);

fprintf('\n===== Bulk reference spacing =====\n');
fprintf('DFT   : %.5f Å\n', ref_DFT);
fprintf('HDNNP : %.5f Å\n', ref_HDNNP);
fprintf('==================================\n\n');

%% =========================================================
% 6. Surface-first ordering
%% =========================================================
% 원래 spacing은 bottom -> free surface 순서
% flip하여 x=1이 free surface가 되도록 변경
rel_DFT_plot   = flip(rel_DFT);
rel_HDNNP_plot = flip(rel_HDNNP);

%% ===== 7. Figure settings =====
fontName = 'Times New Roman';
labelSize = 12;
tickSize = 11;
legendSize = 10;

c_DFT = 'k';
c_HDNNP = '#D55E00';

lw_DFT = 1.5;
lw_HDNNP = 1.7;
markerSize = 6;
axisWidth = 1.0;

%% ===== 8. Figure 4.3: Zn(0001) Surface Relaxation =====
fig = figure('Color','w', 'Position',[150 150 900 550]);
hold on;

% DFT
plot(1:numel(rel_DFT_plot), rel_DFT_plot, '--o', ...
    'Color',c_DFT, ...
    'LineWidth',lw_DFT, ...
    'MarkerSize',markerSize, ...
    'MarkerEdgeColor',c_DFT, ...
    'MarkerFaceColor','w', ...
    'DisplayName','DFT');

% HDNNP
plot(1:numel(rel_HDNNP_plot), rel_HDNNP_plot, '-s', ...
    'Color',c_HDNNP, ...
    'LineWidth',lw_HDNNP, ...
    'MarkerSize',markerSize, ...
    'MarkerEdgeColor',c_HDNNP, ...
    'MarkerFaceColor',c_HDNNP, ...
    'DisplayName','HDNNP');

% Zero reference
yline(0, 'k--', 'LineWidth',1.0, 'HandleVisibility','off');

%% ===== Axis labels =====
xlabel('Interlayer index', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',labelSize);

ylabel('Interlayer relaxation, $\Delta d_{i,i+1}$ (\%)', ...
    'Interpreter','latex', ...
    'FontSize',labelSize);

%% ===== Axis settings =====
xlim([1 15]);
xticks(1:2:15);

set(gca, ...
    'FontName',fontName, ...
    'FontSize',tickSize, ...
    'LineWidth',axisWidth, ...
    'TickDir','in', ...
    'Box','on');

legend('Location','northeast', ...
    'FontName',fontName, ...
    'FontSize',legendSize, ...
    'Box','off');

grid off;

%% ===== 9. Export =====
exportgraphics(fig,'save/fig4_4_2_1_1_zn_surface_relaxation.pdf','ContentType','vector');
exportgraphics(fig,'save/fig4_4_2_1_1_zn_surface_relaxation_600dpi.png','Resolution',600);
%% =========================================================
% Local functions
%% =========================================================

function z = read_z_vasp(filename)

    if ~isfile(filename)
        error("파일이 존재하지 않습니다: %s", filename);
    end

    fid = fopen(filename,'r');

    if fid < 0
        error("파일을 열 수 없습니다: %s", filename);
    end

    line1 = fgetl(fid); %#ok<NASGU>
    line2 = fgetl(fid);

    if ~ischar(line2)
        fclose(fid);
        error("POSCAR/CONTCAR가 비어 있거나 불완전합니다: %s", filename);
    end

    scale = str2double(strtrim(line2));

    if isnan(scale)
        fclose(fid);
        error("scale factor를 읽지 못했습니다: %s", filename);
    end

    lattice = zeros(3,3);

    for i = 1:3
        line = fgetl(fid);

        if ~ischar(line)
            fclose(fid);
            error("lattice vector 줄이 부족합니다: %s", filename);
        end

        lattice(i,:) = sscanf(line,'%f %f %f')';
    end

    lattice = lattice * scale;

    % Element symbols
    fgetl(fid);

    % Atom counts
    nums_line = fgetl(fid);

    if ~ischar(nums_line)
        fclose(fid);
        error("atom number line을 읽지 못했습니다: %s", filename);
    end

    nums = sscanf(nums_line,'%d')';
    nAtoms = sum(nums);

    % Selective dynamics / coordinate type
    line = strtrim(fgetl(fid));

    if startsWith(lower(line),'s')
        coordType = strtrim(fgetl(fid));
    else
        coordType = line;
    end

    coord = zeros(nAtoms,3);

    for i = 1:nAtoms
        line = fgetl(fid);

        if ~ischar(line)
            fclose(fid);
            error("좌표 줄 개수가 부족합니다: %s", filename);
        end

        vals = sscanf(line,'%f %f %f')';

        if numel(vals) < 3
            fclose(fid);
            error("좌표를 제대로 읽지 못했습니다. atom index = %d", i);
        end

        coord(i,:) = vals(1:3);
    end

    fclose(fid);

    if startsWith(lower(coordType),'d')
        cart = coord * lattice;
    else
        cart = coord * scale;
    end

    z = cart(:,3);
end

function z = read_z_xdatcar_last(filename)

    if ~isfile(filename)
        error("파일이 존재하지 않습니다: %s", filename);
    end

    txt = readlines(filename);

    if numel(txt) < 8
        error("XDATCAR 파일이 너무 짧거나 비어 있습니다: %s", filename);
    end

    scale = str2double(strtrim(txt(2)));

    if isnan(scale)
        error("XDATCAR scale factor를 읽지 못했습니다: %s", filename);
    end

    lattice = zeros(3,3);

    for i = 1:3
        vals = sscanf(char(txt(2+i)),'%f %f %f')';

        if numel(vals) < 3
            error("XDATCAR lattice vector를 읽지 못했습니다.");
        end

        lattice(i,:) = vals(1:3);
    end

    lattice = lattice * scale;

    nums = sscanf(char(txt(7)),'%d')';

    if isempty(nums)
        error("XDATCAR atom count line을 읽지 못했습니다: %s", filename);
    end

    nAtoms = sum(nums);

    configIdx = find(contains(txt,"Direct configuration", ...
        "IgnoreCase",true));

    if isempty(configIdx)
        error("XDATCAR에서 Direct configuration을 찾지 못했습니다: %s", filename);
    end

    lastIdx = configIdx(end);

    if lastIdx + nAtoms > numel(txt)
        error("XDATCAR 마지막 configuration의 좌표 줄 수가 부족합니다.");
    end

    coord = zeros(nAtoms,3);

    for i = 1:nAtoms
        vals = sscanf(char(strtrim(txt(lastIdx+i))),'%f %f %f')';

        if numel(vals) < 3
            error("XDATCAR 좌표를 읽지 못했습니다. atom index = %d", i);
        end

        coord(i,:) = vals(1:3);
    end

    cart = coord * lattice;
    z = cart(:,3);
end

function z = read_z_lammps_data(filename)

    if ~isfile(filename)
        error("파일이 존재하지 않습니다: %s", filename);
    end

    txt = readlines(filename);

    idx = find(contains(txt,"Atoms"),1);

    if isempty(idx)
        error("LAMMPS data file에서 Atoms section을 찾지 못했습니다: %s", filename);
    end

    i = idx + 1;

    while i <= numel(txt) && strlength(strtrim(txt(i))) == 0
        i = i + 1;
    end

    raw = [];

    while i <= numel(txt)

        line = strtrim(txt(i));

        if strlength(line) == 0 && ~isempty(raw)
            break;
        end

        vals = sscanf(char(line),'%f')';

        if numel(vals) >= 6
            raw = [raw; vals]; %#ok<AGROW>
        end

        i = i + 1;
    end

    if isempty(raw)
        error("LAMMPS data file에서 atom 좌표를 읽지 못했습니다: %s", filename);
    end

    % atom_style charge: id type q x y z
    z = raw(:,6);
end

function d = get_spacing(z,atomsPerLayer)

    z = sort(z);

    if mod(numel(z),atomsPerLayer) ~= 0
        error("원자 수가 atomsPerLayer로 나누어떨어지지 않습니다.");
    end

    nLayer = numel(z)/atomsPerLayer;
    layerCenter = zeros(nLayer,1);

    for L = 1:nLayer
        idx = (L-1)*atomsPerLayer+1 : L*atomsPerLayer;
        layerCenter(L) = mean(z(idx));
    end

    d = diff(layerCenter);
end

function [relaxPct,bulkRef] = calc_relax(d_surface,d_bulk,refRange)

    if isempty(refRange)
        n = numel(d_bulk);
        refRange = ceil(n*0.25):floor(n*0.75);
    end

    bulkRef = mean(d_bulk(refRange));
    relaxPct = 100*(d_surface-bulkRef)/bulkRef;
end