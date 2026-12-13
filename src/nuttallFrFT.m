function W = nuttallFrFT(beta, u, variant, method)
%NUTTALLFRFT Evaluate the continuous FrFT of a centered Nuttall window.
%   W = nuttallFrFT(beta, u, variant) returns the complex response at
%   the real coordinates u, preserving the orientation of the input.
%   beta is the fractional order in [-1, 1]. alpha = beta * pi / 2.
%   variant defaults to 1 and selects one of the six rows of Table 1.
%
%   W = nuttallFrFT(beta, u, variant, method) selects the evaluation
%   method for fractional orders. 'auto' chooses the closed form when
%   erfi is available and well conditioned. 'closed' requests Eq. (6).
%   'quadrature' integrates Eqs. (4)-(5) directly. At beta = 0 or +/-1,
%   all methods use the exact identity or Fourier expression.
%
%   Example
%       u = linspace(-30, 30, 256);
%       W = nuttallFrFT(0.5, u, 4);
%
%   Silva, Oliveira & Rocha (2025), doi:10.1007/s00034-025-03035-7.
%   See also FractionalNuttall, nuttallCoefficients.

    if nargin < 3
        variant = 1;
    end
    if nargin < 4
        method = 'auto';
    end
    validateattributes(beta, {'numeric'}, ...
        {'real','scalar','finite','>=',-1,'<=',1}, mfilename, 'beta');
    validateattributes(u, {'numeric'}, ...
        {'real','vector','nonempty','finite'}, mfilename, 'u');
    method = validatestring(method, {'auto','closed','quadrature'}, mfilename, 'method');
    a = nuttallCoefficients(variant);
    u = double(u);
    beta = double(beta);

    if beta == 0
        W = zeros(size(u));
        inside = abs(u) <= 0.5;
        W(inside) = timeWindow(u(inside), a);
        return
    end

    % The cosine sum is real and even. Negative orders give the conjugate.
    alpha = abs(beta) * pi / 2;
    if abs(beta) == 1
        W = fourierLimit(u, a);
        return
    end

    hasErfi = exist('erfi', 'builtin') == 5 || exist('erfi', 'file') ~= 0;
    if strcmp(method, 'auto')
        % As cot(alpha) approaches zero the two erfi arguments coalesce
        % at large magnitude. The defining integral remains regular.
        if hasErfi && cot(alpha) >= 1e-2
            method = 'closed';
        else
            method = 'quadrature';
        end
    end
    if strcmp(method, 'closed')
        if ~hasErfi
            error('nuttallFrFT:MissingErfi', ...
                'The closed form requires erfi. Use auto or quadrature instead.');
        end
        W = closedForm(alpha, u, a);
    else
        W = directIntegral(alpha, u, a);
    end
    if beta < 0
        W = conj(W);
    end
end

function w = timeWindow(t, a)
    % Eq. (1), evaluated only on the support [-1/2, 1/2].
    w = a(1) + a(2)*cos(2*pi*t) + a(3)*cos(4*pi*t) + a(4)*cos(6*pi*t);
end

function W = closedForm(alpha, u, a)
    % Expand the cosine sum into seven harmonics (Appendix A).
    % Completing the square leaves one common expression for Eq. (6).
    c = cot(alpha);
    s = csc(alpha);
    root = sqrt(1i * c / 2);
    scale = sqrt((1 - 1i*c) / (1i*c)) / 2;
    W = zeros(size(u));
    for k = -3:3
        weight = a(abs(k) + 1) / (1 + (k ~= 0));
        if weight == 0
            continue
        end
        omega = 2*pi*k;
        z = 1i * (omega - u*s) / (2*root);
        % c^2 - s^2 = -1 avoids subtracting two large quadratic phases.
        phase = (2*omega*s*u - u.^2 - omega^2) / (2*c);
        delta = erfi(z + root/2) - erfi(z - root/2);
        W = W + weight * exp(1i*phase) .* delta;
    end
    W = scale * W;
end

function W = fourierLimit(u, a)
    % Unitary continuous Fourier transform of each truncated exponential.
    W = zeros(size(u));
    for k = -3:3
        x = (u - 2*pi*k) / 2;
        term = ones(size(u));
        nz = x ~= 0;
        term(nz) = sin(x(nz)) ./ x(nz);
        weight = a(abs(k) + 1) / (1 + (k ~= 0));
        W = W + weight * term;
    end
    W = W / sqrt(2*pi);
end

function W = directIntegral(alpha, u, a)
    % Independent reference path using the kernel in Eq. (5).
    c = cot(alpha);
    s = csc(alpha);
    scale = sqrt((1 - 1i*c) / (2*pi));
    W = zeros(size(u));
    for j = 1:numel(u)
        x = u(j);
        integrand = @(t) timeWindow(t, a) .* ...
            exp(1i * (0.5*c*t.^2 - s*x*t));
        value = quadgk(integrand, -0.5, 0.5, 'AbsTol', 1e-13, 'RelTol', 1e-11);
        W(j) = scale * exp(0.5i*c*x^2) * value;
    end
end
