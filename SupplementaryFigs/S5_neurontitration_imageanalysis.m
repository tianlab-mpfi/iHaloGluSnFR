framebefore1=1;
framebefore2=15;
[files, path] = uigetfile('.tif','Select All Image Files', 'MultiSelect','on');
selpath=uigetdir("~/Documents/");

for f = 1:numel(files)
    currtitle=files{f};
    data=bfopen(fullfile(path, files{f}));
    stack=data{1,1};
    %[satmaskdff, throwout30perc] = titrationstableanal(stack, framebefore1, framebefore2, 0.4);
    %[satmaskdff, throwout30perc] = refinedmaskdff_satpixels(stack, framebefore1, framebefore2, 0.4);
    [satmaskdff, throwout30perc, meanf0] = refinedmaskdff_prev3mask_int2(stack, framebefore1, framebefore2, 0.3);
    [satmaskdffmip, finalmask, sat_mask] = refinedmaskdff_satpixels_mip_stable(stack, framebefore1, framebefore2, 0.25);
    %[satmaskdffog, finalmask2, meanf02] = refinedmaskdff_satpixels2(stack, framebefore1, framebefore2, 0.3);
    [satmaskdffint, finalmask3, meanf03] = refinedmaskdff_satpixels2_intersect(stack, framebefore1, framebefore2, 0.3);

    final=satmaskdff;
    final=[satmaskdff meanf03 satmaskdffmip satmaskdffint];
    writematrix(final, strcat(selpath, "/", currtitle(1:end-4), ".csv"));
    imwrite(uint8(finalmask.*255), strcat(selpath, "/", currtitle(1:end-4), "mask.tif"), 'tiff'); 
    imwrite(uint8(finalmask3.*255), strcat(selpath, "/", currtitle(1:end-4), "_intmask.tif"), 'tiff'); 

    %imwrite(uint8(prerefinedmask.*255), strcat(selpath, "/", currtitle(1:end-4), "_premask.tif"), 'tiff'); 
end



