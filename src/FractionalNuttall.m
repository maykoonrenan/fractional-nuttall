function [Win, u, W] = FractionalNuttall(alpha, U, variant)
%FRACTIONALNUTTALL Sample the magnitude of a fractional Nuttall window.
%   Win = FractionalNuttall(alpha, U) uses Nuttall 1 on -U/2:1:U/2.
%   [Win, u, W] = FractionalNuttall(alpha, U, variant) selects a row
%   of Table 1 (1 to 6) and returns the grid and complex transform.
%
%   alpha is an angle in radians in [-pi/2, pi/2]. U is a positive
%   integer span. Both endpoints are included, giving U + 1 samples.
%   Win is abs(W), without plot normalization or decibel offsets.
%
%   Example
%       [Win, u] = FractionalNuttall(0.8, 128);
%       plot(u, Win)
%
%   See also nuttallFrFT, nuttallCoefficients.

    if nargin < 3
        variant = 1;
    end
    validateattributes(alpha, {'numeric'}, ...
        {'real','scalar','finite','>=',-pi/2,'<=',pi/2}, mfilename, 'alpha');
    validateattributes(U, {'numeric'}, ...
        {'real','scalar','finite','integer','positive'}, mfilename, 'U');

    span = double(U);
    u = -span/2 : 1 : span/2;
    W = nuttallFrFT(2 * double(alpha) / pi, u, variant);
    Win = abs(W);
end
