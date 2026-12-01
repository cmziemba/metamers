function mag = wmodbandenergy(mag,targetEnergy,W,Niter)
% Match weighted mean squared magnitudes without matching magnitude means
% or magnitude correlations. W has nonnegative, unit-sum columns. The caller
% retains coefficient phase; positions outside all windows remain unchanged.
% RMS has the same zero-error solutions as energy and improves conditioning.
% Take minimum-norm linearized RMS steps with nonnegativity and backtracking.
% One uniform window gives exact multiplicative scaling in one step.
%
% ziemba 11/26

target = sqrt(max(targetEnergy(:),0));
for iteration = 1:Niter
  current = sqrt(max(W'*(mag.^2),0));
  residual = target-current;
  if norm(residual)<=1e-10*max([norm(target),norm(current),eps]); break; end
  denom = max(current,eps(max(current)));
  J = bsxfun(@rdivide,bsxfun(@times,W,mag),denom');
  step = J*(pinv(J'*J)*residual);
  oldError = sum(residual.^2);
  accepted = false;
  for backtrack = 0:12
    candidate = max(0,mag + (0.5^backtrack)*step);
    actual = sqrt(max(W'*(candidate.^2),0));
    if sum((target-actual).^2)<oldError
      mag = candidate;
      accepted = true;
      break;
    end
  end
  if ~accepted; break; end
end
end
