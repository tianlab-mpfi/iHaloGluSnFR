function masks_ring = ringmasks(L2, curr_ring_dil, ringwidth)
    numLabels = max(L2(:));
    [rows, cols] = size(L2);

    masks_ring = false(rows, cols, numLabels);

    se_outer = strel('disk', curr_ring_dil);
    se_inner = strel('disk', max(curr_ring_dil - ringwidth, 0));

    for k = 1:numLabels
        mask = (L2 == k);
        outer = imdilate(mask, se_outer);
        inner = imdilate(mask, se_inner);
        masks_ring(:,:,k) = outer & ~inner;
    end
end
