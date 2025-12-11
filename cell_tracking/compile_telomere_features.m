%% load .mat files and get the measurements of all colocalized telomeres per cell

clearvars;                           % Clear all variables from workspace (fresh start)

datadir     = '';                    % Directory containing *_cellinfo.mat files (to be filled in)
fileList = dir(fullfile(datadir,'*.mat'));  % List of all .mat files in that directory (not directly used below)


coloc_telos = [];                    % Initialize struct array to hold coloc_telos per cell

% Find all files that end with "_cellinfo.mat" (one per cell or per site)
names = dir(fullfile(datadir,'*_cellinfo.mat'));
for i = 1:numel(names)
    load(fullfile(datadir,names(i).name))     % Load variable "cellinfo" from each file
                                              % Concatenate the coloc_telos field from cellinfo (e.g., per cell) into a struct array
                                              % This assumes "cellinfo.coloc_telos" exists in each file
    coloc_telos(end+1).coloc_telos = [cellinfo.coloc_telos];        
end
   

%% Match LSC optimized image order to LCM cell order
% Here you load two tables containing XY coordinates:
%  - realorder: coordinates in original (LCM) order
%  - optimizedorder: coordinates in optimized (LSC imaging) order
% Then round and pair them so they can be matched later.

realorder = readtable('');           % Table with original order cell positions (file name to be filled in)
optimizedorder = readtable('');      % Table with optimized order cell positions (file name to be filled in)

% Extract X coordinates and round to 3 decimal places
realorderX = table2array(realorder(:,1));
realorderX = round(realorderX,3);
optimizedorderX = table2array(optimizedorder(:,1));
optimizedorderX = round(optimizedorderX,3);

% Extract Y coordinates and round to 3 decimal places
realorderY = table2array(realorder(:,2));
realorderY = round(realorderY,3);
optimizedorderY = table2array(optimizedorder(:,2));
optimizedorderY = round(optimizedorderY,3);

% Combine X and Y into [x y] pairs for each cell
realorderXY = [realorderX,realorderY];          % Original order coordinates
optimizedorderXY = [optimizedorderX,optimizedorderY]; % Optimized order coordinates

%% Get the number of colocalized telomeres per cell
% For each cell, count how many telomeres were classified as colocalized (for example).

coloc_telos1 = [];                    % Will store scalar counts of coloc telos for each cell

% NOTE: "telointsum" must exist in the workspace (e.g., loaded from cell struct),
% and its length is used here as the number of cells.
for i = 1:numel(telointsum)

    % Check if this cell has a non-empty coloc_telos struct with a 'Volume' field
    if isfield(coloc_telos(i).coloc_telos,'Volume')
       % Count the number of elements in coloc_telos(i).coloc_telos
       coloc_telos1(end+1,:) = numel([coloc_telos(i).coloc_telos]);
    else
       % If no coloc_telos or no 'Volume' field, assign 0 colocalized telomeres
       coloc_telos1(end+1,:) = 0;
    end

end


%% match to original cell order exported from movie, then load integrated quiescence durations ("qtimes") for all cells
% "transorder" will map indices from optimized order back to original order,
% using XY positions as the key.

transorder = [];                     % Index mapping from realorder → optimizedorder
temp = [];                           % Temporary logical array for matching
a = [];                              % Stores sum of matches per row (sanity check)

for i = 1:numel(realorderX)          % Loop over each cell in original order
    for o = 1:numel(realorderX)      % Compare against every cell in optimized order
        % Check if XY pair in realorder equals XY pair in optimizedorder (row-wise)
        temp(o,:) = ismember(realorderXY(i,:),optimizedorderXY(o,:),"rows");
    end
    % Find index (or indices) in optimizedorder that match this original cell
    transorder(end+1,:) = find(temp);
    % Sum of matches (should typically be 1 if mapping is unique)
    a(end+1) = sum(temp);
    temp = [];                        % Reset temp for next iteration
end

% Reorder coloc_telos1 (counts per cell) back into original cell order
coloc_telos_reordered = [];
for i = 1:numel(transorder)
    coloc_telos_reordered(i,:) = coloc_telos1(transorder(i));
end

% Load integrated quiescence durations (qtimes) for all cells
% This should bring a variable like "qtimes_allcells" into the workspace
load('qtimes_allcells');