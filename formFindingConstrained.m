function [x, y, z, en, K] = formFindingConstrained(x, y, z, nv, nf, k0, ...
    C, Tf, L0_1, maxstep, dk, nei, iRotation, iconR, lambda)
%FORMFINDINGCONSTRAINED Restore equilibrium while preserving crease angles.
% LAMBDA weights the controlled-angle Jacobian relative to tangent stiffness.

if ~isscalar(lambda) || ~isfinite(lambda) || lambda <= 0
    error('formFindingConstrained:InvalidLambda', ...
        'lambda must be a finite positive scalar.');
end

equilibriumTolerance = 1e-3;
% pinvTolerance = 1e-5;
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

    % Stop after restoring equilibrium on the free degrees of freedom.
    if norm(Pk) < equilibriumTolerance
        break
    end

    J = TransformationD2R(nei, nv, iRotation, x, y, z);
    J12 = J(iconR, freeSequence);
    K22 = K(freeSequence, freeSequence);

    % Suppress drift of the controlled crease angles during correction.
    % du = pinv([K22; lambda*J12], pinvTolerance)* ...
    %     [Pk; zeros(numel(iconR), 1)];
     du = [K22; lambda*J12]\ ...
     [Pk; zeros(numel(iconR), 1)];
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
