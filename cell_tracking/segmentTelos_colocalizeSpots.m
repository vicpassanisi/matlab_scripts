function segmentTelos_colocalizeSpots(currFile,datadirIF,maskdirIF,iFile,coloc_thresh,channelnum_IF,PSF)
% -------------------------------------------------------------------------
% Single–cell 3D analysis of ND2 immunofluorescence images.
%
% This function:
%   1. Loads a multi-channel ND2 stack (DAPI / nucleus, spots(oxo/8-oxoG), telomeres).
%   2. Segments a single nucleus in 3D.
%   3. Segments telomeres in 3D, refines them, and recovers telomeres lost
%      during erosion.
%   4. Segments 8-oxoG "damage" foci in 3D within that nucleus.
%   5. Checks which telomeres contain an 8-oxoG focus (colocalization).
%   6. Saves per-cell summary metrics and object lists to a *_cellinfo.mat file.
%
% INPUTS
%   currFile      – full path to ND2 file
%   datadirIF     – output directory for cellinfo .mat file
%   maskdirIF     – (unused here, reserved for compat) directory for masks
%   iFile         – index of current image / site (used for printing)
%   coloc_thresh  – (unused in current version) colocalization threshold
%   channelnum_IF – number of channels in ND2 file (for interleaving)
%   PSF           – point spread function for deconvolution
%
% OUTPUT
%   Writes <fn2>_cellinfo.mat to datadirIF, containing a struct `cellinfo`
%   with nuclear, telomere, and oxo-foci metrics for 1 valid cell.
% -------------------------------------------------------------------------

timeframe = tic;  
fprintf('site %0.0f\n',iFile);

%% name / file handling

[experimentpath,fn] = fileparts(currFile);  % Split path into folder + filename

fn2 = fn(13:end);  % Trim experiment prefix (assumes first 12 characters are constant)

% Skip processing if this image was already analyzed (cellinfo file exists)
d = exist([datadirIF,fn2,'_cellinfo','.mat'],'file');
if d ~= 0
    return;
end

%% Load Image (ND2) with Bio-Formats

data = bfopen(currFile);          % Load ND2 data + metadata container
reader = bfGetReader(currFile);   % Reader for random plane access
series1_plane1 = bfGetPlane(reader, 1); % First plane (not used directly)

%% Get Metadata (image size and physical voxel size)

omeMeta   = data{1, 4};                             % OME-XML metadata object
stackSizeX = omeMeta.getPixelsSizeX(0).getValue();  % width (pixels)
stackSizeY = omeMeta.getPixelsSizeY(0).getValue();  % height (pixels)
stackSizeZ = omeMeta.getPixelsSizeZ(0).getValue();  % Z slices

% Physical voxel sizes (µm) – not explicitly used later, but kept for reference
voxelSizeXdefaultValue = omeMeta.getPixelsPhysicalSizeX(0).value();           
voxelSizeXdefaultUnit  = omeMeta.getPixelsPhysicalSizeX(0).unit().getSymbol();
voxelSizeX = omeMeta.getPixelsPhysicalSizeX(0).value(ome.units.UNITS.MICROMETER);
voxelSizeXdouble = voxelSizeX.doubleValue();                                  
voxelSizeY = omeMeta.getPixelsPhysicalSizeY(0).value(ome.units.UNITS.MICROMETER);
voxelSizeYdouble = voxelSizeY.doubleValue();                                  
voxelSizeZ = omeMeta.getPixelsPhysicalSizeZ(0).value(ome.units.UNITS.MICROMETER);
voxelSizeZdouble = voxelSizeZ.doubleValue();

%% Identify & Group Channels
% Assumes channel order is interleaved by Z:
%   plane indices: ch1_z1, ch2_z1, ch3_z1, ch1_z2, ch2_z2, ch3_z2, ...

% Channel 1 (nuclear marker, e.g. DAPI)
x = 1;  % starting index for channel 1
o = 1;  % Z-slice index in channel stack
for k = 1:stackSizeZ
    raw1(:,:,o) = bfGetPlane(reader, x);
    x = x + channelnum_IF;  % step by #channels to get same channel at next Z
    o = o + 1;
    t = k + 1; 
end

% Channel 2 (oxo / 8-oxoG)
x = 2;
o = 1;
for k = 1:stackSizeZ
    raw2(:,:,o) = bfGetPlane(reader, x);
    x = x + channelnum_IF;
    o = o + 1;
    t = k + 1; 
end

% Channel 3 (telomere signal)
x = 3;
o = 1;
for k = 1:stackSizeZ
    raw3(:,:,o) = bfGetPlane(reader, x);
    x = x + channelnum_IF;
    o = o + 1;
    t = k + 1; 
end

%% Segment Nucleus (3D from channel 1)

% Convert to double and rescale channels to [0, 1]
real1 = double(raw1);    % nuclear channel
real2 = double(raw2);    % oxo channel
real3 = double(raw3);    % telomere channel
% real4 = double(raw4);

real1_rescale = rescale(real1);
real2_rescale = rescale(real2);
real3_rescale = rescale(real3);
% real4_rescale = rescale(real4);

% Initial binarization and denoising for nucleus
nuc_mask = imbinarize(real1_rescale);  % global threshold on nuclear signal
nuc_mask = medfilt3(nuc_mask);        % 3D median filter to remove salt-and-pepper

% Remove tiny objects and fill nuclear region
nuc_mask = bwareaopen(nuc_mask, 15000);        % enforce minimum 3D size
nuc_mask = imfill(nuc_mask,'holes');
for i = 1:stackSizeZ
    nuc_mask(:,:,i) = imfill(nuc_mask(:,:,i),'holes');
end
nuc_mask = bwmorph3(nuc_mask,'fill');          % fill internal voids in 3D

% Erode slightly to tighten borders, then re-remove tiny objects
SE = strel('sphere', 1);                       % erosion amount
nuc_mask = imerode(nuc_mask,SE);
nuc_mask = bwareaopen(nuc_mask, 10000);

% Dilate to ensure full nucleus coverage
SE = strel('sphere', 8);
nuc_mask = imdilate(nuc_mask,SE);

% Add dummy slices at top/bottom, clear border-touching objects, then remove padding
nuc_mask = cat(3,zeros(size(nuc_mask(:,:,1))),nuc_mask);
nuc_mask = cat(3,nuc_mask,zeros(size(nuc_mask(:,:,1))));
nuc_mask = imclearborder(nuc_mask);
nuc_mask = nuc_mask(:,:,2:end-1);

% Label 3D nuclei and extract basic properties
nuc_label = bwlabeln(nuc_mask);
nuc_info2 = table2cell(regionprops3(nuc_mask,raw1,'Volume','Centroid','MeanIntensity'));
nuc_vol    = cell2mat(nuc_info2(:,1));
nuc_center = cell2mat(nuc_info2(:,2,:)); 

numcells = numel(nuc_vol);

% If multiple nuclei remain, try border-clearing again to keep "interior" cells
if numcells > 1
   nuc_mask = cat(3,zeros(size(nuc_mask(:,:,1))),nuc_mask);
   nuc_mask = cat(3,nuc_mask,zeros(size(nuc_mask(:,:,1))));
   nuc_mask = imclearborder(nuc_mask);
   nuc_mask = nuc_mask(:,:,2:end-1);

   nuc_label = bwlabeln(nuc_mask);
   nuc_info2 = table2cell(regionprops3(nuc_mask,raw1,'Volume','Centroid','MeanIntensity'));
   nuc_vol    = cell2mat(nuc_info2(:,1));
   nuc_center = cell2mat(nuc_info2(:,2,:)); 
   numcells = numel(nuc_vol);
end

% If still multiple nuclei, choose the most circular one in the max-intensity projection
if numcells > 1
   mip = max(nuc_mask, [], 3);            % 2D MIP of nuclear mask
   mip_label = bwlabeln(mip);
   mip_info = regionprops(mip,'Circularity');
   circle = [mip_info.Circularity] == max([mip_info.Circularity]);
   circle = find(circle);
   nuc_label = nuc_label == circle;       % keep only the most circular nucleus
   nuc_mask = nuc_label;

   nuc_label = bwlabeln(nuc_mask);
   nuc_info2 = table2cell(regionprops3(nuc_mask,raw1,'Volume','Centroid','MeanIntensity'));
   nuc_vol    = cell2mat(nuc_info2(:,1));
   nuc_center = cell2mat(nuc_info2(:,2,:)); 
   numcells = numel(nuc_vol);
end

% -------------------------------------------------------------------------
% At this point, the code expects exactly one nucleus in nuc_mask.
% If 0 or >1, it saves a "null" cellinfo and exits.
% -------------------------------------------------------------------------

%% Make sure this image has exactly 1 cell

if numcells == 0
    % No cell detected: save empty cellinfo and stop
    cellinfo = [];
    for i = 1
        cellinfo(i).nuc_vol = 0;
        cellinfo(i).dapisum = 0;
        cellinfo(i).numtels = 0;
        cellinfo(i).numoxos = 0;
        cellinfo(i).telointsum = 0;
        cellinfo(i).coloc_telos = 0;
        cellinfo(i).notcoloc_telos = 0;
    end
    save([datadirIF,fn2,'_cellinfo.mat'],'cellinfo');
    return
end


if numcells > 1
    % More than one nucleus still present: treat as invalid field
    cellinfo = [];
    for i = 1
        cellinfo(i).nuc_vol = 0;
        cellinfo(i).dapisum = 0;
        cellinfo(i).numtels = 0;
        cellinfo(i).numoxos = 0;
        cellinfo(i).telointsum = 0;
        cellinfo(i).coloc_telos = 0;
        cellinfo(i).notcoloc_telos = 0;
    end
    save([datadirIF,fn2,'_cellinfo.mat'],'cellinfo');
    return
end

%% Gather nuclear parameters for the single cell

% Get voxel indices and volumes for nuclear label
nuc_info2 = table2cell(regionprops3(nuc_label,'VoxelIdxList'));
nuc_info2 = cell2mat(nuc_info2); 

nuc_info = regionprops3(nuc_label,'VoxelIdxList','Volume');
nuc_info = table2struct(nuc_info);

% Compute nuclear intensity statistics in oxo channel and total DAPI sum
for i = 1:numcells
    nuc_info(i).oxomeannuc = mean(real2(nuc_info(i).VoxelIdxList));
    nuc_info(i).oxosumnuc  = sum(real2(nuc_info(i).VoxelIdxList));
    nuc_info(i).oxomednuc  = median(real2(nuc_info(i).VoxelIdxList));
    nuc_info(i).oxostdnuc  = std(real2(nuc_info(i).VoxelIdxList));
    nuc_info(i).dapisum    = sum(real1(nuc_info(i).VoxelIdxList));
end

%% Segment telomeres (3D from channel 3)

% Deconvolve telomere channel with PSF
telmask = deconvlucy(real3_rescale,PSF,10);

% Use top-hat filtering slice-by-slice to enhance puncta
for i = 1:stackSizeZ
    se = strel('disk',5*4);
    telmask(:,:,i) = imtophat(real3_rescale(:,:,i),se);
end

telmask2 = telmask;              % copy before threshold (not used later here)

% Threshold and dilate to get candidate telomere regions
telmask = telmask > 0.01;
telmask = imdilate(telmask,strel('sphere', 3));

% Seed points for watershed segmentation based on bright local maxima
mask_em = imextendedmax(real3.*nuc_mask,2);  % extended max to find telomere peaks

SE = strel('sphere', 1);
mask_em = imdilate(mask_em,SE);  % slightly enlarge peaks

% Extract centroids of extended maxima
maskem_label = bwlabeln(mask_em);
maskem_info  = regionprops3(maskem_label,real3,'VoxelIdxList','Volume','Centroid');
maskem_cents = cat(1,maskem_info.Centroid);

% Build a marker image with one voxel per centroid
mask_em2 = zeros(size(nuc_mask));
for i = 1:numel(maskem_cents(:,1))
    mask_em2(round(maskem_cents(i,2)), ...
             round(maskem_cents(i,1)), ...
             round(maskem_cents(i,3))) = 1;
end

% Watershed-based 3D telomere segmentation
real3_mod = imimposemin(imcomplement(imgradient3(real3_rescale)), ...
                        ~telmask | mask_em2);

L = watershed(real3_mod);  % 3D watershed
L(L==1) = 0;               % background
L(L~=0) = 1;               % everything else is foreground
tel_mask = L;
tel_mask = imbinarize(tel_mask); % binary telomere mask
telmask_perim = bwperim(L); 

tel_mask2 = tel_mask; % copy for later, used to define more conservative telomere mask

% Fill any holes slice by slice in telomere mask
for i = 1:stackSizeZ
    tel_mask(:,:,i) = imfill(tel_mask(:,:,i),'holes');
end

% Slightly erode to shrink telomere objects
tel_mask = imerode(tel_mask,strel("sphere",1));

% Remove very small telomere fragments and restrict to nucleus
tel_mask = bwareaopen(tel_mask, 50);
tel_mask = tel_mask.*nuc_mask;

% More conservative (eroded) telomere mask used for later "recovery" step
tel_mask2 = imerode(tel_mask,strel('sphere',2));

% -------------------------------------------------------------------------
% Visualization stack: telomere channel + telomere mask perimeter
% -------------------------------------------------------------------------

%% make mask (for visualization only)

x = 1;
for i = 1:stackSizeZ
    a(:,:,x) = real3_rescale(:,:,i);          % telomere intensity
    x = x + 1;
    a(:,:,x) = bwperim(tel_mask(:,:,i));      % telomere boundary
    x = x + 1;
end

% sliceViewer(a);
tel_mask_img = a; 

%% gather telomere parameters

% Label and measure telomeres in main tel_mask
tel_label = bwlabeln(tel_mask);
tel_info = regionprops3(tel_label,real3, ...
    'VoxelIdxList','Volume','Centroid','WeightedCentroid', ...
    'VoxelValues','VoxelList','PrincipalAxisLength','EquivDiameter');
tel_info = table2struct(tel_info);
numtels  = numel(cat(1,tel_info.Volume));

% Label and measure telomeres in the more conservative tel_mask2
tel_label = bwlabeln(tel_mask2);
tel_info2 = regionprops3(tel_label,real3, ...
    'VoxelIdxList','Volume','Centroid','WeightedCentroid', ...
    'VoxelValues','VoxelList','PrincipalAxisLength','EquivDiameter');
tel_info2 = table2struct(tel_info2);
numtels2  = numel(cat(1,tel_info2.Volume)); 

%% Enforce minimum telomere count per cell

if numtels < 60
    % If there are too few telomeres, treat as invalid cell and save zeros
    cellinfo = [];
    for i = 1
        cellinfo(i).nuc_vol = 0;
        cellinfo(i).dapisum = 0;
        cellinfo(i).numtels = 0;
        cellinfo(i).numoxos = 0;
        cellinfo(i).telointsum = 0;
        cellinfo(i).coloc_telos = 0;
        cellinfo(i).notcoloc_telos = 0;
    end
    save([datadirIF,fn2,'_cellinfo.mat'],'cellinfo');
    return
end

%% recover eroded away telos
% Compare telomeres from tel_mask (tel_info) and tel_mask2 (tel_info2).
% If a telomere from tel_info has <70% of its voxels contained in any
% tel_info2 object, it is considered "lost" by erosion and added back.

c = 0;
a = [];
tempstruct = [];
for i = 1:numel(tel_info)
    for o = 1:numel(tel_info2)
        a = sum(ismember(tel_info2(o).VoxelIdxList, tel_info(i).VoxelIdxList)) > ...
            numel(tel_info2(o).VoxelIdxList) * 0.7;
        c = c + a;
        a = [];
    end
    if c == 0
       % This telomere is present only in tel_info, not in tel_info2; keep it
       tempstruct(end+1).temp = tel_info(i); 
    end
    c = 0;
    a = [];
end

% Append recovered telomeres to conservative list
for i = 1:numel(tempstruct)
    tel_info2(end+1) = tempstruct(i).temp; 
end

% Final telomere list used for downstream metrics and colocalization
tel_info = tel_info2;

% Compute telomere intensities and mean oxo/telomere channel values per telomere
for i = 1:numtels
    tel_info(i).IntensitySum = sum(real3(tel_info(i).VoxelIdxList));
    tel_info(i).oxointmean   = mean(real2(tel_info(i).VoxelIdxList));
    tel_info(i).telointmean  = mean(real3(tel_info(i).VoxelIdxList));
end

tel_centroid = cat(1,tel_info.WeightedCentroid); 

%% spot 8oxoG lesions (3D from channel 2)

% Deconvolution for oxo channel
oxomask = deconvlucy(real2_rescale,PSF,20);

% Top-hat filter to enhance punctate oxo foci in each Z-slice
for i = 1:stackSizeZ
    se = strel('disk',5*4);
    oxomask(:,:,i) = imtophat(real2_rescale(:,:,i),se);
end

oxomask2 = oxomask;           % unused copy
oxomask  = oxomask > 0.024;   % hard-coded intensity threshold
oxo_mask = oxomask;
oxo_mask = bwareaopen(oxo_mask, 4);     % remove tiny objects
oxo_mask = oxo_mask .* nuc_mask;        % restrict to nuclear volume

% Label and measure oxo foci
oxo_label = bwlabeln(oxo_mask);
oxo_info = regionprops3(oxo_label,real2, ...
    'VoxelIdxList','Volume','WeightedCentroid','VoxelValues');
oxo_info = table2struct(oxo_info);
numoxos  = numel(cat(1,oxo_info.Volume));

% Add oxo intensity metrics
for i = 1:numoxos
    oxo_info(i).IntensitySum = sum(oxo_info(i).VoxelValues);
    oxo_info(i).telointmean  = mean(real3(oxo_info(i).VoxelIdxList));
end

%% make mask (telomere + oxo perimeters for visualization)

a = [];
x = 1;
for i = 1:stackSizeZ
    a(:,:,x) = bwperim(tel_mask(:,:,i));  % telomere perimeter
    x = x + 1;
    a(:,:,x) = bwperim(oxo_mask(:,:,i));  % oxo perimeter
    x = x + 1;
end

% sliceViewer(a);
oxotelo_mask_img = a; 

%% Colocalization (oxo foci vs telomeres)
% Determine which telomeres contain an oxo spot (by checking centroid
% membership in telomere voxel list) and vice versa.

coloc_telos    = [];
notcoloc_telos = [];
coloc_oxos     = [];
notcoloc_oxos  = [];

if numoxos > 0
   for i = 1:numtels
       for o = 1:numoxos
           % Check whether the rounded oxo centroid lies inside the telomere voxel list
           if sum(ismember(tel_info(i).VoxelList, round(oxo_info(o).WeightedCentroid), 'rows')) > 0
              % Telomere i has a colocated oxo spot o
              coloc_telos(i).telos = tel_info(i);
              coloc_oxos(o).oxos   = oxo_info(o);
           else
              % This telomere/oxo pair is non-colocal in this check
              notcoloc_telos(i).telos = tel_info(i);
              notcoloc_oxos(o).oxos   = oxo_info(o); 
           end
       end
   end
end

% Flatten struct-of-structs into simple struct arrays
if ~isempty(coloc_telos)
   coloc_telos = [coloc_telos.telos];
end
if ~isempty(notcoloc_telos)
   notcoloc_telos = [notcoloc_telos.telos];
end

if ~isempty(coloc_oxos)
   coloc_oxos = [coloc_oxos.oxos];
end
if ~isempty(notcoloc_oxos)
   notcoloc_oxos = [notcoloc_oxos.oxos];
end

% Remove any telomeres mistakenly left in both coloc and non-coloc lists
if ~isempty(notcoloc_telos) && ~isempty(coloc_telos)
   mem = [];
   mem = ismember([notcoloc_telos.IntensitySum],[coloc_telos.IntensitySum]);
   mem = find(mem);
   for i = 1:numel(mem)
       notcoloc_telos(mem(i)).Volume         = [];
       notcoloc_telos(mem(i)).WeightedCentroid = [];
       notcoloc_telos(mem(i)).VoxelIdxList   = [];
       notcoloc_telos(mem(i)).VoxelValues    = [];
       notcoloc_telos(mem(i)).IntensitySum   = [];
       notcoloc_telos(mem(i)).VoxelList      = [];
       notcoloc_telos(mem(i)).oxointmean     = [];
       notcoloc_telos(mem(i)).telointmean    = [];
   end
   % Keep only struct entries that still have non-empty fields
   notcoloc_telos = notcoloc_telos(all(~cellfun(@isempty,struct2cell(notcoloc_telos))));
end

% Same cleanup for oxo foci
if ~isempty(notcoloc_oxos) && ~isempty(coloc_oxos)
   mem = [];
   cents = [];
   centscoloc = [];
   for i = 1:numoxos
       cents(i,:) = notcoloc_oxos(i).WeightedCentroid;
   end
   for i = 1:numel(coloc_oxos)
       centscoloc(i,:) = coloc_oxos(i).WeightedCentroid;
   end
   mem = ismember(cents,centscoloc,'rows');
   mem = find(mem);
   for i = 1:numel(mem)
       notcoloc_oxos(mem(i)).Volume         = [];
       notcoloc_oxos(mem(i)).WeightedCentroid = [];
       notcoloc_oxos(mem(i)).VoxelIdxList   = [];
       notcoloc_oxos(mem(i)).VoxelValues    = [];
       notcoloc_oxos(mem(i)).IntensitySum   = [];
       notcoloc_oxos(mem(i)).telointmean    = [];
   end
   notcoloc_oxos = notcoloc_oxos(all(~cellfun(@isempty,struct2cell(notcoloc_oxos))));
end

% If any of the colocalization sets are empty, encode as 0 (simpler downstream)
if isempty(coloc_telos)
    coloc_telos = 0;
end

if isempty(notcoloc_telos)
    notcoloc_telos = 0;
end

if isempty(coloc_oxos)
    coloc_oxos = 0;
end

if isempty(notcoloc_oxos)
    notcoloc_oxos = 0;
end

%% gather data to save (per-cell summary in cellinfo struct)

cellinfo = [];
for i = 1:numcells
    cellinfo(i).numtels      = cat(1,numtels);
    cellinfo(i).numoxos      = cat(1,numoxos);
    cellinfo(i).telointsum   = cat(1,tel_info.IntensitySum);
    cellinfo(i).nuc_vol      = nuc_info(i).Volume;
    cellinfo(i).oxonucmean   = nuc_info(i).oxomeannuc;
    cellinfo(i).oxonucmedian = nuc_info(i).oxomednuc;
    cellinfo(i).oxonucstd    = nuc_info(i).oxostdnuc;
    cellinfo(i).coloc_telos  = coloc_telos;
    cellinfo(i).notcoloc_telos = notcoloc_telos;
    cellinfo(i).coloc_oxos   = coloc_oxos;
    cellinfo(i).notcoloc_oxos = notcoloc_oxos;
end

% Save all cell-level results to disk
save([datadirIF,fn2,'_cellinfo.mat'],'cellinfo');

% Close any open figures from visualization code
close all force

% Print runtime
toc(timeframe);
end
