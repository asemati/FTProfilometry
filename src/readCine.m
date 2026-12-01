function [images, info] = readCine(filePath, frames, useMex)
%READCINE  Read frames from a monochrome Phantom .cine file.
%
%   images = readCine(filePath, frames) returns the frames listed in
%   frames as a height-by-width-by-numel(frames) array, row 1 at the top,
%   in the order given (repeated indices give repeated frames). Frames are
%   numbered from 1 at the first frame in the file, not by Phantom image
%   number.
%
%   [images, info] = readCine(...) also returns header information:
%       imageCount     number of frames in the file
%       firstImageNo   Phantom image number of frame 1 (negative before
%                      the trigger). Image n is frame n - firstImageNo + 1.
%       width, height  frame size in pixels
%       bitsPerPixel   8, 10, 12 or 16
%       pixelFormat    storage format as text
%
%   [~, info] = readCine(filePath) reads the header only.
%
%   Handles uncompressed 8- and 16-bit and packed 10- and 12-bit
%   monochrome data. Colour, raw (Bayer) and JPEG cines are not supported.
%   8-bit data comes back as uint8, the rest as uint16. No black or white
%   level correction is applied. 10-bit data is converted to 12-bit values
%   with Phantom's linearisation table.
%
%   Packed data is unpacked by the MEX file unpackCinePixels if it has
%   been compiled, otherwise in MATLAB (slower). Pass useMex = false to
%   force the MATLAB version, e.g. on backgroundPool or a 'Threads' pool,
%   which can't run MEX files.

if nargin < 2
    frames = [];
end
if nargin < 3
    useMex = true;
end

fID = fopen(filePath, 'r', 'l');
if fID < 0
    error('readCine:fileOpen', 'Could not open "%s".', filePath);
end
closeFile = onCleanup(@() fclose(fID));

layout = readHeader(fID, filePath);
info = rmfield(layout, {'offImageOffsets', 'bytesPerFrame', 'bottomUp'});

if isempty(frames)
    images = [];
    return
end

frames = checkFrames(frames, layout.imageCount);

% Read each frame once, in file order, and reorder at the end
[toRead, ~, order] = unique(frames);

numOffsets = toRead(end) - toRead(1) + 1;
fseek(fID, layout.offImageOffsets + 8*(toRead(1) - 1), 'bof');
offsets = fread(fID, numOffsets, 'int64');
if numel(offsets) ~= numOffsets
    error('readCine:truncated', 'The frame offset table in "%s" is incomplete.', filePath);
end
frameOffsets = offsets(toRead - toRead(1) + 1);

pixels = readPixels(fID, layout, frameOffsets, useMex);

% Frames are stored row-major
images = permute(reshape(pixels, layout.width, layout.height, numel(toRead)), [2 1 3]);
clear pixels
if layout.bottomUp
    images = images(end:-1:1, :, :);
end
if ~isequal(toRead, frames)
    images = images(:, :, order);
end

end


function layout = readHeader(fID, filePath)
% Parses CINEFILEHEADER and BITMAPINFOHEADER.

fileType = fread(fID, 2, 'uint8=>char')';
if ~strcmp(fileType, 'CI')
    error('readCine:notCine', '"%s" is not a Phantom cine file.', filePath);
end

fseek(fID, 4, 'bof');
compression = fread(fID, 1, 'uint16');
fseek(fID, 16, 'bof');
layout.firstImageNo = fread(fID, 1, 'int32');
layout.imageCount = fread(fID, 1, 'uint32');
offImageHeader = fread(fID, 1, 'uint32');
fseek(fID, 32, 'bof');
layout.offImageOffsets = fread(fID, 1, 'uint32');

fseek(fID, offImageHeader + 4, 'bof');
layout.width = fread(fID, 1, 'int32');
biHeight = fread(fID, 1, 'int32');
fseek(fID, offImageHeader + 14, 'bof');
biBitCount = fread(fID, 1, 'uint16');
biCompression = fread(fID, 1, 'uint32');

switch compression
    case 0
        % grey or interpolated colour, told apart by biBitCount below
    case 1
        error('readCine:unsupportedFormat', ...
            '"%s" is JPEG-compressed, which readCine does not support.', filePath);
    case 2
        error('readCine:colourImage', ...
            '"%s" holds raw colour (Bayer) images; readCine reads monochrome cines only.', filePath);
    otherwise
        error('readCine:unsupportedFormat', ...
            '"%s" has an unrecognised compression code (%d).', filePath, compression);
end

if layout.width <= 0 || biHeight <= 0
    error('readCine:unsupportedFormat', ...
        '"%s" has an image size of %d by %d, which readCine does not support.', ...
        filePath, layout.width, biHeight);
end
layout.height = biHeight;

switch biCompression
    case 0
        switch biBitCount
            case 8
                layout.bitsPerPixel = 8;
                layout.pixelFormat = 'uncompressed 8-bit';
            case 16
                layout.bitsPerPixel = 16;
                layout.pixelFormat = 'uncompressed 16-bit';
            case {24, 48}
                error('readCine:colourImage', ...
                    '"%s" holds colour images; readCine reads monochrome cines only.', filePath);
            otherwise
                error('readCine:unsupportedFormat', ...
                    '"%s" has %d bits per pixel, which readCine does not support.', ...
                    filePath, biBitCount);
        end
        layout.bottomUp = true;   % uncompressed frames are stored bottom row first
    case 256
        layout.bitsPerPixel = 10;
        layout.pixelFormat = '10-bit packed';
        layout.bottomUp = false;
    case 1024
        layout.bitsPerPixel = 12;
        layout.pixelFormat = '12-bit packed';
        layout.bottomUp = false;
    otherwise
        error('readCine:unsupportedFormat', ...
            '"%s" has an unrecognised pixel format (biCompression = %d).', ...
            filePath, biCompression);
end

numPixels = layout.width*layout.height;
if mod(numPixels*layout.bitsPerPixel, 8) ~= 0
    error('readCine:unsupportedFormat', ...
        '"%s": a %d-by-%d frame at %d bits per pixel is not a whole number of bytes.', ...
        filePath, layout.width, layout.height, layout.bitsPerPixel);
end
layout.bytesPerFrame = numPixels*layout.bitsPerPixel/8;

end


function frames = checkFrames(frames, imageCount)

if ~isnumeric(frames) || ~isreal(frames) || ~isvector(frames) ...
        || any(frames ~= round(frames))
    error('readCine:frames', 'frames must be a vector of frame indices.');
end
frames = double(frames(:));
if any(frames < 1 | frames > imageCount)
    error('readCine:frames', ...
        'Frame indices must be between 1 and %d (the number of frames in the file).', ...
        imageCount);
end

end


function pixels = readPixels(fID, layout, frameOffsets, useMex)
% Returns all requested frames as one column vector.

numFrames = numel(frameOffsets);
stored = {};
k = 1;
while k <= numFrames
    [annotationSize, imageSize] = readFrameLayout(fID, frameOffsets(k));
    checkImageSize(imageSize, layout);

    % Frames that follow on directly from each other are read in one call
    n = 1;
    while k + n <= numFrames && ...
            frameOffsets(k + n) - frameOffsets(k + n - 1) == annotationSize + imageSize
        n = n + 1;
    end

    fseek(fID, frameOffsets(k) + annotationSize, 'bof');
    stored{end + 1} = readFrameData(fID, layout, n, annotationSize); %#ok<AGROW>
    k = k + n;
end
stored = vertcat(stored{:});

switch layout.bitsPerPixel
    case {8, 16}
        pixels = stored;
    case 12
        pixels = unpackPixels(stored, 12, useMex);
    case 10
        pixels = linearise10bit(unpackPixels(stored, 10, useMex));
end

end


function [annotationSize, imageSize] = readFrameLayout(fID, frameOffset)
% Each frame is preceded by an annotation block. Its first uint32 is the
% block size and its last uint32 is the image size in bytes.

fseek(fID, frameOffset, 'bof');
annotationSize = fread(fID, 1, 'uint32');
if isempty(annotationSize) || annotationSize < 8
    error('readCine:corruptFile', 'Invalid frame annotation at byte %d.', frameOffset);
end
fseek(fID, frameOffset + annotationSize - 4, 'bof');
imageSize = fread(fID, 1, 'uint32');

end


function checkImageSize(imageSize, layout)

if isempty(imageSize) || imageSize ~= layout.bytesPerFrame
    error('readCine:frameSize', ...
        ['A frame holds %d bytes, but a %d-by-%d %s frame needs %d; ' ...
         'padded rows are not supported.'], ...
        imageSize, layout.width, layout.height, layout.pixelFormat, layout.bytesPerFrame);
end

end


function stored = readFrameData(fID, layout, numFrames, skipBytes)
% With an 'N*type' precision, fread applies the skip after every N values,
% i.e. after each frame.

if layout.bitsPerPixel == 16
    valuesPerFrame = layout.bytesPerFrame/2;
    precision = sprintf('%d*uint16=>uint16', valuesPerFrame);
else
    valuesPerFrame = layout.bytesPerFrame;
    precision = sprintf('%d*uint8=>uint8', valuesPerFrame);
end

[stored, count] = fread(fID, numFrames*valuesPerFrame, precision, skipBytes);
if count ~= numFrames*valuesPerFrame
    error('readCine:truncated', 'The file ended before all requested frames were read.');
end

end


function pixels = unpackPixels(bytes, bitsPerPixel, useMex)
% MATLAB fallback must match unpackCinePixels.c

if useMex && exist('unpackCinePixels', 'file') == 3
    pixels = unpackCinePixels(bytes, bitsPerPixel);
    return
end

if bitsPerPixel == 12
    % 3 bytes per 2 pixels
    b = reshape(bytes, 3, []);
    b1 = uint16(b(1, :));
    b2 = uint16(b(2, :));
    b3 = uint16(b(3, :));
    pixels = [bitor(bitshift(b1, 4), bitshift(b2, -4));
              bitor(bitshift(bitand(b2, 15), 8), b3)];
else
    % 5 bytes per 4 pixels
    b = reshape(bytes, 5, []);
    b1 = uint16(b(1, :));
    b2 = uint16(b(2, :));
    b3 = uint16(b(3, :));
    b4 = uint16(b(4, :));
    b5 = uint16(b(5, :));
    pixels = [bitor(bitshift(b1, 2), bitshift(b2, -6));
              bitor(bitshift(bitand(b2, 63), 4), bitshift(b3, -4));
              bitor(bitshift(bitand(b3, 15), 6), bitshift(b4, -2));
              bitor(bitshift(bitand(b4, 3), 8), b5)];
end
pixels = pixels(:);

end


function pixels = linearise10bit(codes)
% 10-bit packed data is stored on a non-linear scale. This table converts
% it back to linear 12-bit values. From pycine (linLUT.py),
% https://github.com/ottomatic-io/pycine

persistent lut
if isempty(lut)
    lut = uint16([ ...
    2 5 6 7 8 9 10 11 12 13 14 15 16 17 17 18 ...
    19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 33 ...
    34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 48 ...
    49 50 51 52 53 54 55 56 57 58 59 60 61 62 63 63 ...
    64 65 66 67 68 69 70 71 72 73 74 75 76 77 78 79 ...
    79 80 81 82 83 84 85 86 87 88 89 90 91 92 93 94 ...
    94 95 96 97 98 99 100 101 102 103 104 105 106 107 108 109 ...
    110 110 111 112 113 114 115 116 117 118 119 120 121 122 123 124 ...
    125 125 126 127 128 129 130 131 132 133 134 135 136 137 137 138 ...
    139 140 141 142 143 144 145 146 147 148 149 150 151 152 153 154 ...
    156 157 158 159 160 161 162 163 164 165 167 168 169 170 171 172 ...
    173 175 176 177 178 179 181 182 183 184 186 187 188 189 191 192 ...
    193 194 196 197 198 200 201 202 204 205 206 208 209 210 212 213 ...
    215 216 217 219 220 222 223 225 226 227 229 230 232 233 235 236 ...
    238 239 241 242 244 245 247 249 250 252 253 255 257 258 260 261 ...
    263 265 266 268 270 271 273 275 276 278 280 281 283 285 287 288 ...
    290 292 294 295 297 299 301 302 304 306 308 310 312 313 315 317 ...
    319 321 323 325 327 328 330 332 334 336 338 340 342 344 346 348 ...
    350 352 354 356 358 360 362 364 366 368 370 372 374 377 379 381 ...
    383 385 387 389 391 394 396 398 400 402 404 407 409 411 413 416 ...
    418 420 422 425 427 429 431 434 436 438 441 443 445 448 450 452 ...
    455 457 459 462 464 467 469 472 474 476 479 481 484 486 489 491 ...
    494 496 499 501 504 506 509 511 514 517 519 522 524 527 529 532 ...
    535 537 540 543 545 548 551 553 556 559 561 564 567 570 572 575 ...
    578 581 583 586 589 592 594 597 600 603 606 609 611 614 617 620 ...
    623 626 629 632 635 637 640 643 646 649 652 655 658 661 664 667 ...
    670 673 676 679 682 685 688 691 694 698 701 704 707 710 713 716 ...
    719 722 726 729 732 735 738 742 745 748 751 754 758 761 764 767 ...
    771 774 777 781 784 787 790 794 797 800 804 807 811 814 817 821 ...
    824 828 831 834 838 841 845 848 852 855 859 862 866 869 873 876 ...
    880 883 887 890 894 898 901 905 908 912 916 919 923 927 930 934 ...
    938 941 945 949 952 956 960 964 967 971 975 979 982 986 990 994 ...
    998 1001 1005 1009 1013 1017 1021 1025 1028 1032 1036 1040 1044 1048 1052 1056 ...
    1060 1064 1068 1072 1076 1080 1084 1088 1092 1096 1100 1104 1108 1112 1116 1120 ...
    1124 1128 1132 1137 1141 1145 1149 1153 1157 1162 1166 1170 1174 1178 1183 1187 ...
    1191 1195 1200 1204 1208 1212 1217 1221 1225 1230 1234 1238 1243 1247 1251 1256 ...
    1260 1264 1269 1273 1278 1282 1287 1291 1295 1300 1304 1309 1313 1318 1322 1327 ...
    1331 1336 1340 1345 1350 1354 1359 1363 1368 1372 1377 1382 1386 1391 1396 1400 ...
    1405 1410 1414 1419 1424 1428 1433 1438 1443 1447 1452 1457 1462 1466 1471 1476 ...
    1481 1486 1490 1495 1500 1505 1510 1515 1520 1524 1529 1534 1539 1544 1549 1554 ...
    1559 1564 1569 1574 1579 1584 1589 1594 1599 1604 1609 1614 1619 1624 1629 1634 ...
    1639 1644 1649 1655 1660 1665 1670 1675 1680 1685 1691 1696 1701 1706 1711 1717 ...
    1722 1727 1732 1738 1743 1748 1753 1759 1764 1769 1775 1780 1785 1791 1796 1801 ...
    1807 1812 1818 1823 1828 1834 1839 1845 1850 1856 1861 1867 1872 1878 1883 1889 ...
    1894 1900 1905 1911 1916 1922 1927 1933 1939 1944 1950 1956 1961 1967 1972 1978 ...
    1984 1989 1995 2001 2007 2012 2018 2024 2030 2035 2041 2047 2053 2058 2064 2070 ...
    2076 2082 2087 2093 2099 2105 2111 2117 2123 2129 2135 2140 2146 2152 2158 2164 ...
    2170 2176 2182 2188 2194 2200 2206 2212 2218 2224 2231 2237 2243 2249 2255 2261 ...
    2267 2273 2279 2286 2292 2298 2304 2310 2317 2323 2329 2335 2341 2348 2354 2360 ...
    2366 2373 2379 2385 2392 2398 2404 2411 2417 2423 2430 2436 2443 2449 2455 2462 ...
    2468 2475 2481 2488 2494 2501 2507 2514 2520 2527 2533 2540 2546 2553 2559 2566 ...
    2572 2579 2586 2592 2599 2605 2612 2619 2625 2632 2639 2645 2652 2659 2666 2672 ...
    2679 2686 2693 2699 2706 2713 2720 2726 2733 2740 2747 2754 2761 2767 2774 2781 ...
    2788 2795 2802 2809 2816 2823 2830 2837 2844 2850 2857 2864 2871 2878 2885 2893 ...
    2900 2907 2914 2921 2928 2935 2942 2949 2956 2963 2970 2978 2985 2992 2999 3006 ...
    3013 3021 3028 3035 3042 3049 3057 3064 3071 3078 3086 3093 3100 3108 3115 3122 ...
    3130 3137 3144 3152 3159 3166 3174 3181 3189 3196 3204 3211 3218 3226 3233 3241 ...
    3248 3256 3263 3271 3278 3286 3294 3301 3309 3316 3324 3331 3339 3347 3354 3362 ...
    3370 3377 3385 3393 3400 3408 3416 3423 3431 3439 3447 3454 3462 3470 3478 3486 ...
    3493 3501 3509 3517 3525 3533 3540 3548 3556 3564 3572 3580 3588 3596 3604 3612 ...
    3620 3628 3636 3644 3652 3660 3668 3676 3684 3692 3700 3708 3716 3724 3732 3740 ...
    3749 3757 3765 3773 3781 3789 3798 3806 3814 3822 3830 3839 3847 3855 3863 3872 ...
    3880 3888 3897 3905 3913 3922 3930 3938 3947 3955 3963 3972 3980 3989 3997 4006 ...
    4014 4022 4031 4039 4048 4056 4064 4095 4095 4095 4095 4095 4095 4095 4095 4095 ...
    ]);
end
pixels = lut(codes + 1);
pixels = pixels(:);

end