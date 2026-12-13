function run_tests()
%RUN_TESTS Check the public API and numerical conventions without graphics.
%   From the project root, run addpath('tests'); run_tests

    root = fileparts(fileparts(mfilename('fullpath')));
    savedPath = path;
    restorePath = onCleanup(@() path(savedPath)); %#ok<NASGU>
    addpath(fullfile(root, 'src'))
    tests = {@originalMagnitude, @coefficientTable, @spanAndShape, ...
        @angleToOrder, @timeLimit, @fourierLimit, @evenSymmetry, ...
        @negativeOrder, @nearFourierLimit, @kernelAgreement, @badInputs};
    for n = 1:numel(tests)
        tests{n}();
        fprintf('  PASS  %s\n', func2str(tests{n}))
    end
    fprintf('Passed %d test groups.\n', numel(tests))
end

function originalMagnitude()
    fixture = fullfile(fileparts(mfilename('fullpath')), 'fixtures', 'alpha_0p8_U128.csv');
    expected = dlmread(fixture, ',', 1, 0);
    [y, u, W] = FractionalNuttall(0.8, 128);
    assert(isequal(u, expected(:, 1).'))
    assert(isequal(y, abs(W)))
    err = max(abs(y - expected(:, 2).'));
    assert(err < 1e-10, 'Deviation from the original MATLAB source exceeds 1e-10.')
    fprintf('        Maximum legacy magnitude error     %.3e\n', err)
end

function coefficientTable()
    expected = [3750000 5000000 1250000 126040
                4243801 4973406  782793      0
                3557680 4873960 1442320 126040
                3635819 4891775 1365995 106411
                3125000 4687500 1875000 312500
                3389460 4819730 1610540 180270] / 1e7;
    for v = 1:6
        assert(isequal(nuttallCoefficients(v), expected(v, :)))
    end
end

function spanAndShape()
    [y, u] = FractionalNuttall(0.8, 7);
    assert(isequal(size(y), [1, 8]))
    assert(isequal(u, -3.5:3.5))
    assert(isequal(size(nuttallFrFT(1, linspace(-32, 32, 256))), [1, 256]))
    assert(isequal(size(nuttallFrFT(0.3, [-2; 1; 0; 0.25], 6)), [4, 1]))
    assert(isscalar(nuttallFrFT(0.3, 0)))
end

function angleToOrder()
    [~, u, W] = FractionalNuttall(pi/4, 16, 4);
    assert(max(abs(W - nuttallFrFT(0.5, u, 4))) < 1e-13)
end

function timeLimit()
    t = [-1, -0.5, -0.25, 0, 0.25, 0.5, 1];
    for v = 1:6
        a = nuttallCoefficients(v);
        edge = a(1) - a(2) + a(3) - a(4);
        middle = a(1) - a(3);
        expected = [0, edge, middle, sum(a), middle, edge, 0];
        assert(max(abs(nuttallFrFT(0, t, v) - expected)) < 1e-14)
    end
end

function fourierLimit()
    % Harmonic orthogonality on a unit interval fixes these exact values.
    u = 2*pi*(-4:4);
    for v = 1:6
        a = nuttallCoefficients(v);
        expected = [0, a(4:-1:2)/2, a(1), a(2:4)/2, 0] / sqrt(2*pi);
        assert(max(abs(nuttallFrFT(1, u, v) - expected)) < 1e-14)
        assert(max(abs(nuttallFrFT(-1, u, v) - expected)) < 1e-14)
    end
    [y, grid, W] = FractionalNuttall(pi/2, 16);
    assert(isequal(y, abs(nuttallFrFT(1, grid))))
    assert(all(isfinite(W)))
end

function evenSymmetry()
    u = [-20, -1.25, 0, 1.25, 20];
    for v = 1:6
        W = nuttallFrFT(0.1, u, v);
        assert(max(abs(W - fliplr(W))) < 1e-11)
    end
end

function negativeOrder()
    u = [-8; -0.3; 0; 2; 10];
    positive = nuttallFrFT(0.65, u, 3);
    negative = nuttallFrFT(-0.65, u, 3);
    assert(max(abs(negative - conj(positive))) < 1e-13)
end

function nearFourierLimit()
    u = [-24, -1.1, 0, 4.75, 8.2];
    W = nuttallFrFT(1 - 1e-12, u, 4);
    assert(max(abs(W - nuttallFrFT(1, u, 4))) < 1e-9)
    assert(max(abs(W - nuttallFrFT(1 - 1e-12, u, 4, 'quadrature'))) < 1e-13)
end

function kernelAgreement()
    % Check both phase and magnitude against the independent integral.
    u = [-64, -16.25, -3, -0.4, 0, 0.5, 3.25, 8, 32];
    if isempty(which('erfi'))
        mustFail(@() nuttallFrFT(0.5, u, 1, 'closed'))
        a = nuttallFrFT(0.5, u, 1, 'auto');
        b = nuttallFrFT(0.5, u, 1, 'quadrature');
        assert(max(abs(a - b)) < 1e-13)
        fprintf('        No erfi. Checked fallback only.\n')
        return
    end
    worst = 0;
    for beta = [0.1, 0.5, 0.9]
        for v = 1:6
            exact = nuttallFrFT(beta, u, v, 'closed');
            ref = nuttallFrFT(beta, u, v, 'quadrature');
            assert(all(isfinite(exact)) && all(isfinite(ref)))
            worst = max(worst, max(abs(exact - ref)));
        end
    end
    assert(worst < 1e-10, 'Closed form and direct integral differ by more than 1e-10.')
    fprintf('        Maximum complex integral error     %.3e\n', worst)
end

function badInputs()
    mustFail(@() FractionalNuttall(2, 32))
    mustFail(@() FractionalNuttall(NaN, 32))
    mustFail(@() FractionalNuttall(0.5, 0))
    mustFail(@() FractionalNuttall(0.5, 1.5))
    mustFail(@() nuttallCoefficients(0))
    mustFail(@() nuttallCoefficients(7))
    mustFail(@() nuttallCoefficients(2.5))
    mustFail(@() nuttallFrFT(1.1, 0))
    mustFail(@() nuttallFrFT(-1.1, 0))
    mustFail(@() nuttallFrFT([0, 1], 0))
    mustFail(@() nuttallFrFT(0.5, []))
    mustFail(@() nuttallFrFT(0.5, Inf))
    mustFail(@() nuttallFrFT(0.5, 1i))
    mustFail(@() nuttallFrFT(0.5, ones(2)))
    mustFail(@() nuttallFrFT(0.5, 0, 1, 'unknown'))
end

function mustFail(f)
    try
        f();
    catch
        return
    end
    error('tests:ExpectedError', 'Invalid input accepted by %s.', func2str(f))
end
