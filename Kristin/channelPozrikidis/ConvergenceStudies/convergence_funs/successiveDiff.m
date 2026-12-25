function d = successiveDiff(Uall, comp, normType)

[nE, nN] = size(Uall);
d = zeros(nE, nN-1);

for j = 1:nE
    for i = 1:nN-1
        diffU = Uall{i,j}(:,comp) - Uall{i,j+1}(:,comp);
        switch normType
            case 'L2'
                d(i,j) = sqrt(mean(diffU.^2));
            case 'Linf'
                d(i,j) = max(abs(diffU));
        end
    end
end

end