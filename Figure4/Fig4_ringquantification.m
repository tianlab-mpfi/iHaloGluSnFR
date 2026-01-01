
[file, path] = uigetfile('.tif','Select All Image Files', 'MultiSelect','on');
[file2, path2] = uigetfile('.tif','Select All Image Files', 'MultiSelect','on');
selpath=uigetdir("~/Documents/");

framebefore1=1;
framebefore2=8;
sensitivity=0.7;
perckeep=0.7;
b=21; %21 for gcamp, 20 for Halo
maxplot=4;%for 5 pulse
%maxplot=6; %for 10 pulse
outputname="gcamp"


currtitle=file;
data=bfopen(fullfile(path, file));
reddata=bfopen(fullfile(path2, file2));
stack=data{1,1};
stackred=reddata{1,1};

%20 is max
beforeframes=framebefore1:framebefore2;
[j k]= size(stack);
stack_b=stack;
[m n]=size(stack_b{1,1});


imregion1=zeros(m,n,j);
for a=1:j %this is to unpack cell array to a 3d matrix
    imregion1(:,:,a)=stack_b{a,1};
end
IM=imregion1;


imformask=mean(IM,3);
%imformask = max(IM, [], 3);



mask=ones(m, n);
figure
imshow(uint8(mask.*255))

f0=zeros(m, n, length(beforeframes));
for a=1:length(beforeframes)
%%%%take average of before glut frames
    currframe=beforeframes(a);
    f0(:,:,a)=stack_b{currframe,1};
end
f0mean=mean(f0,3);
stdf0=std(f0);


%%do this for red
f0=zeros(m, n, length(beforeframes));
for a=1:length(beforeframes)
%%%%take average of before glut frames
    currframe=beforeframes(a);
    f0(:,:,a)=stackred{currframe,1};
end
f0meanred=mean(f0,3);
currregred=stackred{b-1, 1}; %bc peak for halo is earlier!
%%


%b is the stack of interest
currreg=stack_b{b, 1};
before=f0mean.*mask;
curr_seg=double(currreg).*mask;
ind_nonzero=find(mask>0);
currdffmat=pixelDFF50(before, curr_seg, ind_nonzero);


figure %plots template overlay on averageDFF
title('dF/F Heatmap')
colormap(vidiris(10));
imagesc((currdffmat))
colorbar
caxis([0 maxplot])
axis off
daspect([1 1 1])
hold off


cmap = vidiris(10);
curr_scaled = mat2gray(currdffmat, [0 maxplot]);   % scale to [0,1]
indexed = gray2ind(curr_scaled, 10);
rgbImage = ind2rgb(indexed, cmap);

% Save as PNG (will be exactly size(currdffmat))
imwrite(rgbImage, strcat(selpath, "/", outputname, string(maxplot), "max_dff", '.tif'))



Kmedian = medfilt2(curr_scaled);
Kmedian = medfilt2(Kmedian);
imshow(Kmedian)
bw=imbinarize(Kmedian, 'adaptive', 'Sensitivity', 0.5, 'ForegroundPolarity', 'bright');
figure
imshow(uint8(bw.*255))
%bw=imbinarize(Kmedian, 'adaptive', 'Sensitivity', 0.01, 'ForegroundPolarity', 'bright');
%bw=refinedrembottom99(imformask.*bw, 0.6); %for the other slice2 roi2d 10p
bw=refinedrembottom99(imformask.*bw, 0.75); %for the other slice2 roi2d 5p
%bw=refinedrembottom99(imformask.*bw, 0.25); %for slice1 roi3e 10p
%bw=refinedrembottom99(imformask.*bw, 0.3); %for slice1 roi3e 5p
figure
imshow(uint8(bw.*255))




imwrite(uint8(bw.*255), strcat(selpath, "/", outputname, 'bw5p.tif'))


D = bwdist(~bw);
%imshow(D,[])
%%Take the conplement so that light pixels> high elevations, dark represent
%%low
D = -D;
%imshow(D,[])
%title('Complement of Distance Transform')
I2 = imcomplement(D); %added
I3 = imhmin(D,1); %added
L = watershed(I3);
%this line sets pixels outside the ROI to be 0
L(~bw) = 0; %%0s and 1s either in mask or not

cc=bwconncomp(L);
S = regionprops(cc, 'Area', 'Circularity');
L = labelmatrix(cc);
BW2 = ismember(L, find([S.Area] <= 600 & [S.Area]>35& [S.Circularity]>0.1));
%BW2 = ismember(L, find([S.Area] <= 600 & [S.Area]>25& [S.Circularity]>0.1));

figure
imshow(label2rgb(BW2,'jet','k','shuffle'))
cc2=bwconncomp(BW2);
L2 = labelmatrix(cc2);
figure
imshow(label2rgb(L2,'jet','k','shuffle'))

stats = regionprops(cc2, 'Centroid');

% Overlay label numbers
for k = 1:numel(stats)
    c = stats(k).Centroid;
    text(c(1), c(2), num2str(k), ...
        'Color', 'w', 'FontSize', 12, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center');
end

hold off;

imwrite((label2rgb(L2,'jet','k','shuffle')), strcat(selpath, "/", "colorwatershed.tif"))


imwrite(rgb2gray(label2rgb(L2,'jet','k','shuffle')), strcat(selpath, "/", "graywatershed.tif"))

%ring dilations

stackgreen = tiffreadVolume('~/Documents/GS_Halo/2508_2phalo/JF585_CA3CA1/250815_JF585/LT585L/images/fordff/slice2roi2d/5pulserect_2/Result of LT585L-Slice2-ROI2D-8-2X-5P_ChanB_avg3.tif');  % loads into [rows x cols x frames]
%stackgreen = tiffreadVolume('~/Documents/GS_Halo/2508_2phalo/JF585_CA3CA1/250815_JF585/LT585L/images/fordff/slice2roi2d/5pulse/AVG_Result of Result of LT585L-Slice2-ROI2D-8-2X-5P_001_ChanB_ds5.tif');
stackgreen = double(stackgreen);                   % convert to double for calculations

stackred = tiffreadVolume('~/Documents/GS_Halo/2508_2phalo/JF585_CA3CA1/250815_JF585/LT585L/images/fordff/slice2roi2d/5pulserect_2/Result of Result of LT585L-Slice2-ROI2D-8-2X-5P_002_ChanC_avg3.tif');  % loads into [rows x cols x frames]
%stackred = tiffreadVolume('~/Documents/GS_Halo/2508_2phalo/JF585_CA3CA1/250815_JF585/LT585L/images/fordff/slice2roi2d/5pulse/AVG_Result of Result of LT585L-Slice2-ROI2D-8-2X-5P_001_ChanC_ds5.tif');  % loads into [rows x cols x frames]
stackred = double(stackred);     

numcells= cc2.NumObjects;
ringwidth= 5;
all_dils= 0:5:75;

rows_total = numcells * numel(all_dils);
roi_col = zeros(rows_total,1);
dil_col = zeros(rows_total,1);
green_col = zeros(rows_total,1);
red_col = zeros(rows_total,1);

row_idx = 1;

[rows, cols, numFrames] = size(stackred);

% Reshape stacks to [pixels x frames] once (faster than doing in loop)
stackgreen_2d = reshape(stackgreen, rows*cols, numFrames);
stackred_2d   = reshape(stackred,   rows*cols, numFrames);

% --- Loop over dilations
for d = all_dils
    % Get independent ring masks for this dilation
    L2_ring = ringmasks(L2, d, ringwidth);   % size = [rows x cols x numcells]

    for p = 1:numcells
        % Current ROI mask (cell body/bouton)
        currL_cell = (L2 == p);
        ind_nonzero = find(currL_cell);

        % Extract green trace
        trace_green = mean(stackgreen_2d(ind_nonzero, :), 1);   % [1 x frames]
        trace_green = trace_green(:);                           % [frames x 1]

        % DFF green
        F0_green = mean(trace_green(1:8));
        dff_green = (trace_green ./ F0_green) - 1;
        wholemaskgreen = max(dff_green);

        % Current ring mask (red channel)
        if d == 0
            currL_ring = currL_cell;
        else
            currL_ring = L2_ring(:,:,p);
        end
        ind_nonzero_r = find(currL_ring);

        % Extract red trace
        trace_red = mean(stackred_2d(ind_nonzero_r, :), 1);   % [1 x frames]
        trace_red = trace_red(:);                             % [frames x 1]
        plot(trace_red)
        % DFF red
        F0_red = mean(trace_red(1:8));
        dff_red = (trace_red ./ F0_red) - 1;
        wholemaskred = max(dff_red);

        % Save row
        roi_col(row_idx)   = p;
        dil_col(row_idx)   = d;
        green_col(row_idx) = wholemaskgreen;
        red_col(row_idx)   = wholemaskred;

        row_idx = row_idx + 1;
    end
end

finalT = table(roi_col, dil_col, green_col, red_col, ...
    'VariableNames', {'roi','curr_ring_dil','wholemaskgreen','wholemaskred'});
writetable(finalT, strcat(selpath, "/", 'slice2_roi2d_boutondffs_5pulse_iterate0to75_trace.csv'))
