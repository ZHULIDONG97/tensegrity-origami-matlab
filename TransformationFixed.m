function [T, nf] = TransformationFixed(fixX, fixY, fixZ, n)
%TRANSFORMATIONFIXED Reorder fixed degrees of freedom before free ones.

fX = length(fixX);
fY = length(fixY);
fZ = length(fixZ);

nf = fX + fY + fZ;

constrained = fixX;
constrained(fX+1:fX+fY) = fixY + n;
constrained(fX+fY+1 : fX+fY+fZ) = fixZ + 2*n;

T = eye(3*n, 3*n);
num = 1;
num2 = 1;
total = nf;
for i = 1:3*n
    changed = 0;
    for j = 1:total
        if i == constrained(j)
            constrained(j) = [];
            T1(num, :) = T(i,:);
            changed = 1;
            num = num + 1;
            total = total - 1;
            break;
        end
    end
    if changed == 0
        T2(num2,:) = T(i,:);
        num2 = num2 + 1;
    end
end

T = [T1; T2];

end
