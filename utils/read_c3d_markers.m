% read_c3d_markers
%
% Synthax:
% data = read_c3d_markers(filename)
%
% Description: Minimal reader for C3D motion-capture files (Intel byte
% order, float or integer point data). Only the 3D marker trajectories and
% their labels are returned (analog channels are ignored).
%
% INPUTS:
% (1) filename:     path to the .c3d file
%
% OUTPUTS:
% (1) data:         struct with fields
%                   .xyz     [nFrames x nMarkers x 3] marker positions
%                            (units of the file, see .units)
%                   .valid   [nFrames x nMarkers] logical (residual >= 0)
%                   .labels  {1 x nMarkers} marker labels
%                   .units   point units (e.g. 'm')
%                   .rate    frame rate [Hz]
%                   .frames  [first, last] frame numbers stored in the file
%
% Last modified: 24/11/2026, Mathieu Dubied, ETH Zurich

function data = read_c3d_markers(filename)

    fid = fopen(filename, 'r', 'ieee-le');
    if fid < 0
        error('read_c3d_markers: cannot open %s', filename);
    end
    b = fread(fid, inf, 'uint8=>uint8');
    fclose(fid);

    if b(2) ~= 80
        error('read_c3d_markers: %s is not a C3D file', filename);
    end

    % HEADER (16-bit words, 1-based) ______________________________________
    word   = @(i) double(typecast(b(2*i-1:2*i), 'int16'));
    nPts   = word(2);
    nAn    = word(3);                                   % analog samples per frame
    first  = word(4);
    last   = word(5);
    scale  = double(typecast(b(13:16), 'single'));      % words 7-8
    dataBlock = word(9);
    rate   = double(typecast(b(21:24), 'single'));      % words 11-12

    % PARAMETER SECTION (labels and units only) ___________________________
    pBlock = double(b(1));
    i = (pBlock-1)*512 + 5;                             % first group/parameter
    groups = containers.Map('KeyType','double','ValueType','char');
    params = struct('group',{},'name',{},'value',{});
    while true
        nChar = double(typecast(b(i), 'int8'));
        gid   = double(typecast(b(i+1), 'int8'));
        if nChar == 0, break; end
        name = char(b(i+2:i+1+abs(nChar)).');
        j = i + 2 + abs(nChar);
        off = double(typecast(b(j:j+1), 'int16'));
        nxt = j + off;
        j = j + 2;
        if gid < 0
            groups(-gid) = name;
        else
            dtype = double(typecast(b(j), 'int8'));
            nd = double(b(j+1));
            dims = double(b(j+2:j+1+nd)).';
            j = j + 2 + nd;
            n = prod([dims, 1]);
            raw = b(j:j+n*abs(dtype)-1);
            if dtype == -1                              % characters
                if nd >= 2
                    val = cellstr(reshape(char(raw), dims(1), []).').';
                else
                    val = strtrim(char(raw.'));
                end
            elseif dtype == 1
                val = double(typecast(raw, 'int8'));
            elseif dtype == 2
                val = double(typecast(raw, 'int16'));
            else
                val = double(typecast(raw, 'single'));
            end
            params(end+1) = struct('group', gid, 'name', name, 'value', {val}); %#ok<AGROW>
        end
        if off == 0, break; end
        i = nxt;
    end
    getp = @(g, n) params(find(arrayfun(@(p) strcmp(p.name, n) && ...
        isKey(groups, p.group) && strcmp(groups(p.group), g), params), 1)).value;
    labels = strtrim(getp('POINT', 'LABELS'));
    units  = getp('POINT', 'UNITS');

    % POINT DATA __________________________________________________________
    nFrames = last - first + 1;
    perFrame = 4*nPts + nAn;
    d0 = (dataBlock-1)*512;
    if scale < 0                                        % float format
        raw = typecast(b(d0+1 : d0+4*perFrame*nFrames), 'single');
        arr = double(reshape(raw, perFrame, nFrames).');
    else                                                % integer format
        raw = typecast(b(d0+1 : d0+2*perFrame*nFrames), 'int16');
        arr = double(reshape(raw, perFrame, nFrames).');
        arr(:, 1:4*nPts) = arr(:, 1:4*nPts)*scale;
    end
    pts = reshape(arr(:, 1:4*nPts), nFrames, 4, nPts);  % [frame, xyzr, marker]

    data.xyz    = permute(pts(:, 1:3, :), [1 3 2]);
    data.valid  = squeeze(pts(:, 4, :)) >= 0;
    data.labels = labels;
    data.units  = units;
    data.rate   = rate;
    data.frames = [first, last];
end
