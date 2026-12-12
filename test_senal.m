t = (0:size(ecg,1)-1)/fs;

figure
plot(t, ecg(:,1))
xlabel('Tiempo (s)')
ylabel('Amplitud')
title(['ECG ' datos.id ' - ' datos.sig_name{1}])
grid on