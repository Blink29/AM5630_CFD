clear;
clc;
close all;

TDMA = readmatrix('midline_TDMA.dat');
GS   = readmatrix('midline_GS.dat');

figure;

plot(TDMA(:,1), TDMA(:,2), 'r-', 'LineWidth', 1.5);
hold on;
plot(GS(:,1), GS(:,2), 'b--', 'LineWidth', 1.5);

xlabel('x');
ylabel('Temperature, T');
title('Midline Temperature Comparison');
legend('TDMA', 'Gauss-Seidel', 'Location', 'best');
grid on;