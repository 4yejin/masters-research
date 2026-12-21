%% Zn2+ Hydration Trajectory Preprocessing
% Parses LAMMPS trajectories generated under an external electric field.
% Extracts timestep, frame index, z-coordinate, and hydration coordination
% number for each Zn2+ observation.
% Identifies required data columns from the dump header.
% Excludes incomplete trajectory frames and saves processed data as MAT files.
% Existing parsed files are skipped to avoid repeated processing.

clear; clc;

%% ===== 1. Path =====
base_dir = 'Z:/4_SIMPLE_NN/7_final_ver_1/6_largescale_2/z_new_2/_only_dump_for_presentation_42_5_7';
save_dir = fullfile(base_dir, 'parsed_CN');

if ~exist(save_dir,'dir')
    mkdir(save_dir);
end

%% ===== 2. Select efield files =====
all_files = dir(fullfile(base_dir,'*.lammpstrj'));

file_names = {all_files.name};
is_efield = contains(lower(file_names),'efield');

files = all_files(is_efield);

% Sort using leading number
file_numbers = nan(length(files),1);

for i = 1:length(files)
    token = regexp(files(i).name,'^(\d+)_','tokens','once');

    if ~isempty(token)
        file_numbers(i) = str2double(token{1});
    else
        file_numbers(i) = inf;
    end
end

[~,order] = sort(file_numbers);
files = files(order);

fprintf('\n============================================================\n');
fprintf('Zn2+ hydration dump parsing\n');
fprintf('============================================================\n');

%% ===== 3. Atom type =====
type_Zn2 = 7;

%% ===== 4. Parse each dump =====
for f = 1:length(files)

    file_name = files(f).name;
    file_path = fullfile(base_dir,file_name);

    [~,base_name,~] = fileparts(file_name);
    output_file = fullfile(save_dir,[base_name '_CN.mat']);

    fprintf('\n[%02d/%02d] %s\n',f,length(files),file_name);

    % Skip if already parsed
    if exist(output_file,'file')
        fprintf('    Already parsed -> skipped\n');
        continue;
    end

    fid = fopen(file_path,'r','n','UTF-8');

    if fid == -1
        warning('Could not open %s',file_name);
        continue;
    end

    %% Output arrays
    timestep_all = [];
    frame_all = [];
    z_all = [];
    CN_all = [];

    frame_count = 0;

    while true

        %% Find TIMESTEP
        line = fgetl(fid);

        if ~ischar(line)
            break;
        end

        if ~startsWith(strtrim(line),'ITEM: TIMESTEP')
            continue;
        end

        timestep_line = fgetl(fid);

        if ~ischar(timestep_line)
            break;
        end

        timestep = str2double(strtrim(timestep_line));

        %% NUMBER OF ATOMS
        line = fgetl(fid);

        if ~ischar(line) || ~startsWith(strtrim(line),'ITEM: NUMBER OF ATOMS')
            break;
        end

        nAtoms_line = fgetl(fid);

        if ~ischar(nAtoms_line)
            break;
        end

        nAtoms = str2double(strtrim(nAtoms_line));

        %% BOX BOUNDS
        line = fgetl(fid);

        if ~ischar(line) || ~startsWith(strtrim(line),'ITEM: BOX BOUNDS')
            break;
        end

        valid_box = true;

        for k = 1:3
            if ~ischar(fgetl(fid))
                valid_box = false;
                break;
            end
        end

        if ~valid_box
            break;
        end

        %% ATOMS
        atom_header = fgetl(fid);

        if ~ischar(atom_header) || ~startsWith(strtrim(atom_header),'ITEM: ATOMS')
            break;
        end

        header_tokens = split(strtrim(atom_header));
        column_names = header_tokens(3:end);

        idx_type = find(column_names == "type",1);
        idx_z = find(column_names == "z",1);
        idx_cn = find(column_names == "c_cn_h2o",1);

        if isempty(idx_type) || isempty(idx_z) || isempty(idx_cn)
            fclose(fid);
            error('Required columns were not found in %s',file_name);
        end

        nColumns = length(column_names);

        %% Read complete frame
        formatSpec = repmat('%f',1,nColumns);

        tmp = textscan(fid,formatSpec,nAtoms,...
            'CollectOutput',true);

        if isempty(tmp) || isempty(tmp{1})
            fprintf('    Incomplete final frame detected -> ignored\n');
            break;
        end

        data = tmp{1};

        if size(data,1) ~= nAtoms || size(data,2) ~= nColumns
            fprintf('    Incomplete final frame detected -> ignored\n');
            break;
        end

        frame_count = frame_count + 1;

        %% Extract only Zn2+
        idx = data(:,idx_type) == type_Zn2;

        if any(idx)

            nZn = sum(idx);

            timestep_all = [timestep_all; repmat(timestep,nZn,1)];
            frame_all = [frame_all; repmat(frame_count,nZn,1)];
            z_all = [z_all; data(idx,idx_z)];
            CN_all = [CN_all; data(idx,idx_cn)];

        end

        %% Progress
        if mod(frame_count,500) == 0
            fprintf('    Frames parsed : %d\n',frame_count);
        end

    end

    fclose(fid);

    %% ===== Save =====
    save(output_file,...
        'timestep_all',...
        'frame_all',...
        'z_all',...
        'CN_all',...
        'file_name',...
        '-v7.3');

    fprintf('    Complete frames : %d\n',frame_count);
    fprintf('    Zn2+ records    : %d\n',length(CN_all));
    fprintf('    Saved           : %s\n',output_file);

end

fprintf('\n============================================================\n');
fprintf('Parsing completed.\n');
fprintf('Future analyses can use the MAT files directly.\n');
fprintf('============================================================\n');