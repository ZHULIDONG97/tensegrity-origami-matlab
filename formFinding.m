function [x, y, z, en, K, ft] = formFinding(x, y, z, nv, nf, k0, ...
    C, Tf, L0_1, maxstep, dk)
%FORMFINDING Restore equilibrium after a prescribed nodal displacement.


equilibriumTolerance = 1e-3;
P0 = zeros(3*nv-nf, 1);
nodeSequence = Tf*(1:3*nv)';
freeSequence = nodeSequence(nf+1:end);
invL0 = diag(L0_1);
restLength = 1./invL0;
energyWeight = k0(:).*invL0;
d = zeros(3*nv, 1);

while true
    [K, l, ~, ft] = tangentStiffness(x, y, z, C, L0_1, k0, Tf);
    Pk = P0 - ft(nf+1:3*nv);
    en = 0.5*sum(energyWeight.*(l-restLength).^2);

    if norm(Pk) < equilibriumTolerance
        break
    end

    % du = pinv(K(freeSequence, freeSequence),equilibriumTolerance)*Pk;
    du = K(freeSequence, freeSequence)\Pk;
    normDu = norm(du);
    if normDu > maxstep
        du = du*(maxstep/normDu);
    end

    dt = [dk; du];
    d(nodeSequence) = dt;
    x = real(x + d(1:nv));
    y = real(y + d(nv+1:2*nv));
    z = real(z + d(2*nv+1:3*nv));
end
end
