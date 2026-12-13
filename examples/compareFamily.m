function compareFamily()
%COMPAREFAMILY Compare Nuttall 1 through 6 at three fractional orders.
%   Run addpath('src', 'examples') from the project root first.
%   The horizontal axis is the continuous transform coordinate u.

    figure('Color', 'w', 'Name', 'Fractional Nuttall windows', ...
        'Position', [80 80 1080 880]);
    for variant = 1:6
        [u, magnitude] = compareOrders(variant);
        subplot(3, 2, variant)
        plotResponses(u, magnitude, 'dB');
        title(sprintf('Nuttall %d', variant))
        if mod(variant, 2) == 1
            ylabel('Magnitude (dB)')
        end
        if variant >= 5
            xlabel('Fractional coordinate u')
        end
        if variant == 1
            legend('\beta = 1.0', '\beta = 0.5', '\beta = 0.1', 'Location', 'southwest')
        end
    end
end
