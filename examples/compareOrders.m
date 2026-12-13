function [u, magnitude, beta] = compareOrders(variant)
%COMPAREORDERS Compare three fractional orders for one Nuttall variant.
%   compareOrders(4) plots the main lobe and the full positive half of
%   the response. [u, magnitude, beta] = compareOrders(4) returns data
%   without opening a figure. Each row has unit peak magnitude.
%
%   Run addpath('src', 'examples') from the project root first.

    if nargin == 0
        variant = 4;
    end
    u = linspace(0, 64, 2049);
    beta = [1, 0.5, 0.1];
    magnitude = zeros(numel(beta), numel(u));
    for j = 1:numel(beta)
        response = abs(nuttallFrFT(beta(j), u, variant));
        magnitude(j, :) = response / max(response);
    end
    if nargout > 0
        return
    end

    figure('Color', 'w', 'Name', sprintf('Nuttall %d', variant), ...
        'Position', [100 100 1100 430]);
    for panel = 1:2
        subplot(1, 2, panel)
        if panel == 1
            plotResponses(u, magnitude, 'linear');
            xlim([0 24])
            ylim([0 1.04])
            title(sprintf('Nuttall %d  |  Main lobe', variant))
            ylabel('Relative magnitude')
            legend('\beta = 1.0', '\beta = 0.5', '\beta = 0.1', 'Location', 'northeast')
        else
            plotResponses(u, magnitude, 'dB');
            title('Magnitude in decibels')
            ylabel('Relative magnitude (dB)')
        end
        xlabel('Fractional coordinate u')
    end
end
