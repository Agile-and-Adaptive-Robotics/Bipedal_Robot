function overlap = fr_bundlePenetration(poses)
% Compare the actual solved BPA capsules at each simultaneous pose.
overlap = 0;
for i = 1:numel(poses)
    parts = poses{i};
    for a = 1:numel(parts)
        for b = a+1:numel(parts)
            x = parts(a); y = parts(b);
            if x.branch==y.branch && x.section==y.section; continue; end
            d = fr_segmentDistance(x.p1, x.p2, y.p1, y.p2);
            overlap = max(overlap, x.r + y.r - d);
        end
    end
end
end
