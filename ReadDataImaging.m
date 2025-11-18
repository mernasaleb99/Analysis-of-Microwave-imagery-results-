clc
clear all
close all

c0=3e8;
f0=6.5e9;
lambda=c0/f0;
Nf=15;
X=linspace(-5*lambda,5*lambda,41)*1e3;
K=2*pi/lambda;
Kmax=2*K;
Kx=linspace(-Kmax,Kmax,50);
SNR=30;

for in=1:21

    % Specify the file name
    filename = ['C:\Users\18329\Documents\Merna\2D\ObjectTrue\model_opt_' num2str(in) '_SParameter1.S1P'];

    % Open the file
    fileID = fopen(filename, 'r');

    % Define the number of header lines to skip
    numHeaderLines = 10;

    % Read the data from the file, skipping header lines
    data = textscan(fileID, '%f %f %f', 'HeaderLines', numHeaderLines);

    % Close the file
    fclose(fileID);

    % Convert the data into a numeric array
    data = cell2mat(data);

    freq=data(:,1);
    S11_obj(in,:)=data(:,2).*exp(i*data(:,3)/180*pi);


    % Specify the file name
    filename = ['C:\Users\18329\Documents\Merna\2D\epr_24\PSF5\model_opt_' num2str(in) '_SParameter1.S1P'];

    % Open the file
    fileID = fopen(filename, 'r');

    % Define the number of header lines to skip
    numHeaderLines = 10;

    % Read the data from the file, skipping header lines
    data = textscan(fileID, '%f %f %f', 'HeaderLines', numHeaderLines);

    % Close the file
    fclose(fileID);

    % Convert the data into a numeric array
    data = cell2mat(data);

    freq=data(:,1);
    S11_PSF5(in,:)=data(:,2).*exp(i*data(:,3)/180*pi);


    % Specify the file name
    filename = ['C:\Users\18329\Documents\Merna\2D\epr_24\PSF15\model_opt_' num2str(in) '_SParameter1.S1P'];

    % Open the file
    fileID = fopen(filename, 'r');

    % Define the number of header lines to skip
    numHeaderLines = 10;

    % Read the data from the file, skipping header lines
    data = textscan(fileID, '%f %f %f', 'HeaderLines', numHeaderLines);

    % Close the file
    fclose(fileID);

    % Convert the data into a numeric array
    data = cell2mat(data);

    freq=data(:,1);
    S11_PSF15(in,:)=data(:,2).*exp(i*data(:,3)/180*pi);

    % Specify the file name
    filename = ['C:\Users\18329\Documents\Merna\2D\epr_24\PSF25\model_opt_' num2str(in) '_SParameter1.S1P'];

    % Open the file
    fileID = fopen(filename, 'r');

    % Define the number of header lines to skip
    numHeaderLines = 10;

    % Read the data from the file, skipping header lines
    data = textscan(fileID, '%f %f %f', 'HeaderLines', numHeaderLines);

    % Close the file
    fclose(fileID);

    % Convert the data into a numeric array
    data = cell2mat(data);

    freq=data(:,1);
    S11_PSF25(in,:)=data(:,2).*exp(i*data(:,3)/180*pi);

    % Specify the file name
    filename = ['C:\Users\18329\Documents\Merna\2D\epr_24\PSF35\model_opt_' num2str(in) '_SParameter1.S1P'];

    % Open the file
    fileID = fopen(filename, 'r');

    % Define the number of header lines to skip
    numHeaderLines = 10;

    % Read the data from the file, skipping header lines
    data = textscan(fileID, '%f %f %f', 'HeaderLines', numHeaderLines);

    % Close the file
    fclose(fileID);

    % Convert the data into a numeric array
    data = cell2mat(data);

    freq=data(:,1);
    S11_PSF35(in,:)=data(:,2).*exp(i*data(:,3)/180*pi);

end

%% Calibration and FT

for iff=1:Nf

    S11_obj(:,iff)=S11_obj(:,iff)-S11_obj(end,iff);
    S11_PSF5(:,iff)=S11_PSF5(:,iff)-S11_PSF5(end,iff);
    S11_PSF15(:,iff)=S11_PSF15(:,iff)-S11_PSF15(end,iff);
    S11_PSF25(:,iff)=S11_PSF25(:,iff)-S11_PSF25(end,iff);
    S11_PSF35(:,iff)=S11_PSF35(:,iff)-S11_PSF35(end,iff);

    S11_objc(:,iff)=[flipud(S11_obj(2:end,iff))
        S11_obj(:,iff)];
    S11_PSF5c(:,iff)=[flipud(S11_PSF5(2:end,iff))
        S11_PSF5(:,iff)];
    S11_PSF15c(:,iff)=[fliplr(S11_PSF15(2:end,iff))
        S11_PSF15(:,iff)];
    S11_PSF25c(:,iff)=[fliplr(S11_PSF25(2:end,iff))
        S11_PSF25(:,iff)];
    S11_PSF35c(:,iff)=[fliplr(S11_PSF35(2:end,iff))
        S11_PSF35(:,iff)];

    S11_objc(:,iff)=awgn(squeeze(S11_objc(:,iff)), SNR,'measured');
    S11_PSF5c(:,iff)=awgn(squeeze(S11_PSF5c(:,iff)), SNR,'measured');
    S11_PSF15c(:,iff)=awgn(squeeze(S11_PSF15c(:,iff)), SNR,'measured');
    S11_PSF25c(:,iff)=awgn(squeeze(S11_PSF25c(:,iff)), SNR,'measured');
    S11_PSF35c(:,iff)=awgn(squeeze(S11_PSF35c(:,iff)), SNR,'measured');

    for ikx=1:length(Kx)

        S11_objF(ikx,iff)=sum(transpose(S11_objc(:,iff)).*exp(-i*Kx(ikx)*X));
        S11_PSF5F(ikx,iff)=sum(transpose(S11_PSF5c(:,iff)).*exp(-i*Kx(ikx)*X));
        S11_PSF15F(ikx,iff)=sum(transpose(S11_PSF15c(:,iff)).*exp(-i*Kx(ikx)*X));
        S11_PSF25F(ikx,iff)=sum(transpose(S11_PSF25c(:,iff)).*exp(-i*Kx(ikx)*X));
        S11_PSF35F(ikx,iff)=sum(transpose(S11_PSF35c(:,iff)).*exp(-i*Kx(ikx)*X));

    end
end

%% Solving systems of equations

for ikx=1:length(Kx)

    A=[transpose(S11_PSF5F(ikx,:)) transpose(S11_PSF15F(ikx,:)) transpose(S11_PSF25F(ikx,:)) transpose(S11_PSF35F(ikx,:))];
    b=[transpose(S11_objF(ikx,:))];

    fcontF(ikx,:)=pinv(A)*b;

end

%% inv FT

X1=linspace(min(X),max(X),100);

for iz=1:4
    for ix=1:length(X)
        fcont(ix,iz)=sum(transpose(fcontF(:,iz)).*exp(-i*Kx*X(ix)));
    end
    fcont_int(:,iz)=interp1(X,fcont(:,iz),X1);
end

Ideal=zeros(100,4);
Ideal(49:51,2)=1;
Ideal(39:42,3)=1;
Ideal(59:61,3)=1;

for iz=1:4
    
    IMAGRES(:,iz)=abs(fcont_int(:,iz))/max(max(abs(fcont_int)));
    
    subplot(4,1,iz)
    plot(X1,IMAGRES(:,iz))
    hold on
    plot(X1,Ideal(:,iz),'r')
    grid
    ylim([0 1])
    xlabel('\it x \rm(mm)')
    ylabel('normalized image')
    title (['iz=' num2str(iz)])
end









