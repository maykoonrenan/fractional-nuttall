function a = nuttallCoefficients(variant)
%NUTTALLCOEFFICIENTS Get [a0 a1 a2 a3] for Nuttall variant 1 through 6.
%   Coefficients follow Table 1 of Silva, Oliveira & Rocha (2025),
%   https://doi.org/10.1007/s00034-025-03035-7. The time interval is
%   centered at zero, so every cosine enters with a plus sign.

    validateattributes(variant, {'numeric'}, ...
        {'real','scalar','finite','integer','>=',1,'<=',6}, mfilename, 'variant');
    coefficients = [ ...
        0.3750000  0.5000000  0.1250000  0.0126040
        0.4243801  0.4973406  0.0782793  0.0000000
        0.3557680  0.4873960  0.1442320  0.0126040
        0.3635819  0.4891775  0.1365995  0.0106411
        0.3125000  0.4687500  0.1875000  0.0312500
        0.3389460  0.4819730  0.1610540  0.0180270
    ];
    a = coefficients(variant, :);
end
