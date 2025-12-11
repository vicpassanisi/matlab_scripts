% === Convert per-frame nuclear centroids (in pixels) to global stage
% === coordinates (in Nikon motorized stage units, e.g. microns).
%
% This block is meant to run *inside* the main tracking loop, after you've:
%   - segmented nuclei (nuc_mask)
%   - extracted nuc_info
%   - defined nuc_center (x,y centroid per live cell)
%   - computed numlivecells
%   - have:
%       * real1  = stitched 3x3 image used for segmentation/tracking
%       * bfReaderJian2 = BioformatsImage handle for the ORIGINAL,
%                        UNSTITCHED ND2 that was used to create the stitch.
%
% IMPORTANT: stitching screws up the image-center coordinates in the
% metadata. So we do NOT trust the stitched file's metadata for stage
% coordinates. Instead, we load the unstitched ND2 and read the stage
% position of tile 5, which is the center tile of the 3x3 grid and thus
% corresponds to the true center of the stitched image.

% Preallocate vectors to hold global X/Y stage coordinates
globalX = zeros(numlivecells,1);
globalY = zeros(numlivecells,1);

% Get the stage position (X,Y) from the UNSTITCHED reference ND2 metadata.
% The original acquisition was a 3x3 tiled image (tiles 1–9). Tile 5 is:
%
%   1  2  3
%   4  5  6
%   7  8  9
%
% so the physical stage position of tile 5 corresponds to the center of
% the stitched 3x3 field. We therefore read the stage coordinates of
% plane 5 (index 5-1 in Bio-Formats' 0-based Java indexing) and treat
% those coordinates as the *true* stitched image center.
image_center = [ ...
    double(bfReaderJian2.metadata.getPlanePositionX(5-1,0).value), ...
    double(bfReaderJian2.metadata.getPlanePositionY(5-1,0).value)];

% Use the stitched nuclear image to get the image size in pixels.
% real1 is the stitched 3x3 nuclear channel for the current frame.
raw_IFF = real1;

% Reset to dynamic-length vectors (we'll fill entries 1:numlivecells below)
globalX = [];
globalY = [];

% Loop over each live cell in the current frame and compute its global
% stage coordinates based on its (x,y) pixel offset from the stitched
% image center.
for t = 1:numlivecells

    % ----- X coordinate -----
    % Compare nucleus x-position to the horizontal midline (stitched image center in pixels)
    if nuc_center(t,1) > numel(raw_IFF(1,:,1))/2
        % Nucleus is to the RIGHT of stitched image center.
        % Subtract pixel offset times pixel size from the stage X of tile 5.
        globalX(t) = image_center(1,1) ...
            - ((nuc_center(t,1) - (numel(raw_IFF(1,:,1))/2))) * 1.289173; 
        % 1.289173 microns/pixel at 10x on Nikon1 (empirically determined).
    else
        % Nucleus is to the LEFT of stitched image center.
        % Add pixel offset times pixel size to the stage X of tile 5.
        globalX(t) = image_center(1,1) ...
            + ((numel(raw_IFF(1,:,1))/2) - nuc_center(t,1)) * 1.289173;
    end

    % ----- Y coordinate -----
    % Compare nucleus y-position to the vertical midline (stitched image center in pixels)
    if nuc_center(t,2) > numel(raw_IFF(:,1,1))/2
        % Nucleus is BELOW stitched image center in the image.
        % Add pixel offset times pixel size to the stage Y of tile 5.
        globalY(t) = image_center(1,2) ...
            + ((nuc_center(t,2) - (numel(raw_IFF(:,1,1))/2))) * 1.289173;
    else
        % Nucleus is ABOVE stitched image center in the image.
        % Subtract pixel offset times pixel size from the stage Y of tile 5.
        globalY(t) = image_center(1,2) ...
            - ((numel(raw_IFF(:,1,1))/2) - nuc_center(t,2)) * 1.289173;
    end
end