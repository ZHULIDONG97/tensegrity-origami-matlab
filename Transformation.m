function [T, nf, nc] = Transformation(fixX, fixY, fixZ, conX, conY, conZ, n)
%TRANSFORMATION Reorder fixed, controlled, and free nodal degrees of freedom.

fX = length(fixX);
fY = length(fixY);
fZ = length(fixZ);
cX = length(conX);
cY = length(conY);
cZ = length(conZ);

nf = fX + fY + fZ;
nc = cX + cY + cZ;

constrained = fixX;
constrained(fX+1:fX+fY) = fixY + n;
constrained(fX+fY+1 : fX+fY+fZ) = fixZ + 2*n;

constrained(nf+1:nf+cX) = conX;
constrained(nf+cX+1:nf+cX+cY) = conY + n;
constrained(nf+cX+cY+1 : nf+nc) = conZ + 2*n;


T = eye(3*n, 3*n);
num = 1;
num2 = 1;
total = nc+nf;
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
