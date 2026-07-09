


function main;
clear all;
% % ??????? ????????? ???????? )))))))))))))))))))))))))))))))))))))))))))
% ChoisKomponenta - ????? ???????? (??????????) ???????: (P-SV, SH)
%             ChoisKomponenta = 0  - ??? ??? ??????????: U_z, U_r, U_phi
%             ChoisKomponenta = 1  - ????? ????????:     U_z
%             ChoisKomponenta = 2  - ????? ????????:     U_r
%             ChoisKomponenta = 3  - ????? ????????:     U_phi

% ChoisIntegral -  ?????? ???????? ???????: (P-SV, SH)
%             ChoisIntegral = 0  - ???? ???? ??????????: [0, w/Vp]+[w/Vp,w/Vs]
%             ChoisIntegral = 1  - ?????? ????????:      [0, w/Vp]
%             ChoisIntegral = 2  - ?????? ????????:      [w/Vp, w/Vs]
%             ChoisIntegral = 12 - ??? ????????? ????? ?:[0, w/Vs]

% ChiselnijIntegral -  ????? ???????????? ?? ?:
%   !!         ChiselnijIntegral = 1  - ????????????? (P-SV, SH)
%              ChiselnijIntegral = 2  - ???????? (P-SV)
%              ChiselnijIntegral = 3  - ????? ? ?????? ??????? (P-SV)

% KrokIntegr   -  ?????? ???????? ??? ???????????? ?? ?: (P-SV, SH)
%             KrokIntegr = 1 - ????????? ????? ???????? ?????
%                              ???? ???????? ???????? ???????????? ???????
%
%             KrokIntegr = 2 - ????????? ????? ???????? ????????????
%                              ???? ???????? ???????? ???????????? ??????

% Metod_Rec_Nad_Pid - ????? ?????????? ??????? (P-SV)
%             Metod_Rec_Nad_Pid = 0 - ???????????
%             Metod_Rec_Nad_Pid = 1 - ??? ????????
%             Metod_Rec_Nad_Pid = 2 - ??? ????????
%   !!!       Metod_Rec_Nad_Pid = 3 - ??? ????????, 6?6 ? ?????????? ?? ??????????
%             Metod_Rec_Nad_Pid = 4 - ??? ????????, ?????? ????????
% MetodPHI_Nad_Pid  - ????? ?????????? ??????? ??_ ?????????? Uphi (SH)
%                      MetodPHI_Nad_Pid = 1 - ??? ???????? !! ?? ?????? ???????
%                      MetodPHI_Nad_Pid = 2 - ??? ????????

% IF_4x4_OR_6x6  - ????? ?????????? ??????????  (P-SV)
%             IF_4x4_OR_6x6 = 0   -   4?4 ???????
%             IF_4x4_OR_6x6 = 1   -   6?6 ???????
% Zona_FIN = =Zona_Far_Intern_Near - ? _??? ???? ?????????? ????
%             Zona_Far_Near = 0 - ??? ????
%             Zona_Far_Near = 1 - ??????   { ???  r}
%             Zona_Far_Near = 2 - ???????? { ?  1/r} + ?????_{?  1/rr}
%POLE      - ??? ???? ???????
%             POLE=0  - ????? ???????? ??????? ?? ??????????? ?????????
%             POLE=1  - ?????? P ?? S  ?? ?????????? ?????????

ChoisKomponenta   = 0;
ChoisIntegral     = 12;
ChiselnijIntegral = 1;
KrokIntegr        = 1;
Metod_Rec_Nad_Pid = 3; %!!??? ??????? ?????????? ???? ????? ??????????????? 6?6
MetodPHI_Nad_Pid  = 1;
IF_4x4_OR_6x6     = 0;
Zona_Far_Near = 1;
POLE = 0
Inverse = 1;
disp(' ---------------- Main Function ------------------ ');
clc;
global  tI Hw UxPfft UxSfft UyPfft UySfft UzPfft UzSfft VpKv VsKv k w mue h s KilkistShariv wI m Vp Vs KilRozbuttjaInt KytPhi r N Fmax t Ht ;
%*********************************************************************************
%***********************  ????????? ??????  **************************************
%*****************************
%***************************************************
format long e;
KilkistShariv =4 % set quantity of layers (встановити кількість шарів для зчитування)
% s =2
hs=[30];  % Array of hs values to iterate through
nFur =11            %?????????????? ??? ???????? ??????? length(wI) = 2^nFur
KilRozbuttjaInt =2000 %?????????????? ??? ???????????? ?? ?
%phi_gr=239.5;
%phi_gr=330.9;
%phi_gr=281.7;
%phi_gr=257.7;
%phi_gr=330.;
%phi_gr=0.112;

%KytPhi=phi_gr*pi/180
%stop




%*********************************************************************************
%***********************  ???????? ??????   *************************************
%*********************************************************************************

%%_______ ?????? ?????? ??????????  ? ??????? ???????_____________
 %UPr   = load('ONS_X.arr');
% Prepare list of .nd Earth model files in folder
modelDir = 'content';
modelList = dir(fullfile(modelDir, 'Model_*.nd'));

%
 %N = length(UPr)
%N=11167
%N=5573
%N=71812; %26000
N= 72000
%N=8210;
%N=14948;%1570
%NN=2^(nFur)
%??????? ???????? ???????????? ????
Ht=0.05;
%Ht=3
 Fmax1=0.5;%10.0 %0.8; %0.3; %2.4;%10.0;%1.;%10.;%1.0;%2.0;%10.0;%10.0;
Fmin1=0.1;
Tmax=N*Ht
Fmax=1/(2*Ht)
 %Hf=1/(2*Tmax)
 Hf=1/Tmax

%Hf=2.44200240561554*10^(-3)
%Hf=Fmax/N;
%Hf=0.2;
%Hf=9.76681723842887*10^(-3)
Hw=2*pi*Hf;
Wmax=2*pi*Fmax
Wmax1=2*pi*Fmax1
Wmin1=2*pi*Fmin1;

%Hw=0.1;
%fI=[Hf:Hf:Fmax];
%wI=[Hw:Hw:Wmax];
wI=[Hw:Hw:Wmax1];
 %wI=[Hw:Hw:Wmax1];
%??????? ???????? ?? ????

%Ht=1/(2*Fmax);
%Ht=1.25*10^(-2);
%Tmax=N*Ht;
tI=[Ht:Ht:Tmax];


Tmax
%_______________________-----------------------------
% Loop through each hs value
for hsIndex = 1:length(hs)
    currentHs = hs(hsIndex)*1000;
    fprintf('Processing hs = %d\n', currentHs);
    
    % Loop through each model
    for currentModelIndex = 1:numel(modelList)
    % Load current .nd model and map columns to hj, Vpj, Vsj, Rhoj
    modelPath = fullfile(modelDir, modelList(currentModelIndex).name);
    % Read ALL numeric rows (even after text like 'mantle') by parsing line-by-line.
    fid = fopen(modelPath,'r');
    numericRows = [];
    if fid ~= -1
        line = fgetl(fid);
        while ischar(line)
            % Skip lines that contain letters (e.g., 'mantle', 'outer-core', etc.)
            if isempty(regexp(line,'[A-Za-z]','once'))
                vals = sscanf(line,'%f');
                if numel(vals) == 4
                    numericRows = [numericRows; vals.']; %#ok<AGROW>
                end
            end
            line = fgetl(fid);
        end
        fclose(fid);
    else
        error('Cannot open model file: %s', modelPath);
    end
    modelData = numericRows;    
    s=0;
    % Use ALL numeric levels found in the file (crust, mantle, core, etc.)
    preMantleLevels = 1:(KilkistShariv*2);
    layerData = modelData(preMantleLevels, :)*1000; % [hj, Vpj, Vsj, rhoj]   
    layerData

    depthRaw = layerData(:, 1).';  % depth boundaries (may repeat)
    VpRaw    = layerData(:, 2).';
    VsRaw    = layerData(:, 3).';
    RhoRaw   = layerData(:, 4).';

    % Use "bottom" layer properties at each boundary:
    % when depth repeats, keep the LAST occurrence (the values below the boundary)
    [~, lastIdx] = unique(depthRaw, 'last');
    lastIdx = sort(lastIdx); % keep increasing depth order
    depthB = depthRaw(lastIdx);
    VpB    = VpRaw(lastIdx);
    VsB    = VsRaw(lastIdx);
    RhoB   = RhoRaw(lastIdx);

    % If `currentHs` is between two consecutive depth boundaries, insert it as a new boundary.
    % The properties at `currentHs` come from the previous (shallower) boundary (i.e., we split a layer).
    insertedHs = false;
    for i = 1:length(depthB)-1
        if depthB(i) < currentHs && currentHs < depthB(i+1)
            if i == 1
                % Special handling when the source is in the first layer:
                % add TWO new boundaries: one at currentHs/2 and one at currentHs.
                %  - 0 .. currentHs/2 uses properties of the first layer bottom
                %  - currentHs/2 .. currentHs uses properties of the *second* layer bottom
                midHs  = currentHs/2;
                depthB = [depthB(1) midHs currentHs depthB(2:end)];
                VpB    = [VpB(1)    VpB(1) VpB(1)    VpB(2:end)];
                VsB    = [VsB(1)    VsB(1) VsB(1)    VsB(2:end)];
                RhoB   = [RhoB(1)   RhoB(1) RhoB(1)  RhoB(2:end)];
                % Source boundary is at currentHs; layer just above it has index 2.
                s      = 2;
            else
                % Default behavior for deeper layers: add a single boundary at currentHs.
                depthB = [depthB(1:i) currentHs depthB(i+1:end)];
                VpB    = [VpB(1:i)    VpB(i)    VpB(i+1:end)];
                VsB    = [VsB(1:i)    VsB(i)    VsB(i+1:end)];
                RhoB   = [RhoB(1:i)   RhoB(i)   RhoB(i+1:end)];
                % `s` is the layer index *above* the source boundary (after split).
                s      = i;
            end
            insertedHs = true;
            break;
        end
    end

    % If `currentHs` exactly matches an existing boundary, just compute `s` safely.
    if ~insertedHs
        idx = find(depthB == currentHs, 1, 'first');
        if ~isempty(idx)
            % If source is exactly on boundary `idx`, it sits between layers `idx-1` and `idx`.
            % Use the layer above the boundary (idx-1), with the same "min 2" rule.
            layerAbove = idx - 1;
            s = min(max(2, layerAbove), length(depthB)-1);
            insertedHs = true;
        end
    end

    % If `currentHs` is deeper than the last boundary, append it and duplicate last properties.
    if ~insertedHs && currentHs > depthB(end)
        depthB = [depthB currentHs];
        VpB    = [VpB VpB(end)];
        VsB    = [VsB VsB(end)];
        RhoB   = [RhoB RhoB(end)];
        s = length(depthB) - 1; % last valid layer index (source at new deepest boundary)
    end

    % Convert boundaries -> layer thicknesses and per-layer properties (from "bottom" values)
    hj   = diff(depthB);  %cc        % thickness of each layer
    Vpj  = VpB(1:end-1);
    Vsj  = VsB(1:end-1);
    Rhoj = RhoB(1:end-1);
    s
TenM= mainZRPhi_System_Inverse(ChoisIntegral,ChoisKomponenta,Metod_Rec_Nad_Pid,IF_4x4_OR_6x6, MetodPHI_Nad_Pid, Zona_Far_Near, hj, Vpj, Vsj, Rhoj,s);
    for jj=1:N
Mxz(jj)=TenM(jj);
Myz(jj)=TenM(N+jj) ;
Mzz(jj)=TenM(2*N+jj);
Mxx(jj)=TenM(3*N+jj);
Myy(jj)=TenM(4*N+jj);
Mxy(jj)=TenM(5*N+jj);
    end;
% %________________ ??? ??????? ???? ??? ????? ? ?????? ?????______________
% Mal_Pidrjad=figure;
% figure(Mal_Pidrjad);
% %%----------
% subplot(6,1,1);
% hold;   grid;   title( 'M_xz ');
% plot (tI,Mxz,'r');
% %%----------
% subplot(6,1,2);
% hold;   grid;   title( 'M_yz ');
% plot (tI,Myz,'g');
% %%----------
% subplot(6,1,3);
% hold;   grid;   title( 'M_zz ');
% plot (tI,Mzz,'b');
% %%----------
% subplot(6,1,4);
% 
% hold;   grid;   title( 'M_xx ');
% plot (tI,Mxx,'y');
% %%----------
% subplot(6,1,5);
% hold;   grid;   title( 'M_yy ');
% plot (tI,Myy,'k');
% %%----------
% subplot(6,1,6);
% hold;   grid;   title( 'M_xy ');
% plot (tI,Mxy,'m');

%????? ? ????
 r2 = 't, s \n';
 r3 = 'M(t)*, N-m \n';
 r4 = '03 02 2022     08 04 36.508\n';
 r5 = '0 0 \n';
 %r6 = '11167 5.0000000000000E-0001 6 \n';
 r6 = '72000  5.000000000000000000E-0002 6 \n';
% r2 = '';
% r3 = '';
% r4 = '';
% r5 = '';
% r6 = ''0

% Extract model name (without .nd extension) and create output folder.
% Save inside modelName folder, grouped by currentHs.
[~, modelName, ~] = fileparts(modelList(currentModelIndex).name);
outputFolder = fullfile('output', modelName, sprintf('hs_%d', currentHs));
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

[FMxz,mes]   = fopen(fullfile(outputFolder, sprintf('Mxz_hs_%d.arr', currentHs)), 'w');
    r1 = 'Eigenvalues, ~~~ Mxz ~~~ component\n';
    fprintf(FMxz,r1);fprintf(FMxz,r2);fprintf(FMxz,r3);
    fprintf(FMxz,r4);fprintf(FMxz,r5);fprintf(FMxz,r6);
[FMyz,mes]   = fopen(fullfile(outputFolder, sprintf('Myz_hs_%d.arr', currentHs)), 'w');
    r1 = 'Eigenvalues, ~~~ Myz ~~~ component \n';
    fprintf(FMyz,r1);fprintf(FMyz,r2);fprintf(FMyz,r3);
    fprintf(FMyz,r4);fprintf(FMyz,r5);fprintf(FMyz,r6);
[FMzz,mes]   = fopen(fullfile(outputFolder, sprintf('Mzz_hs_%d.arr', currentHs)), 'w');
    r1 = 'Eigenvalues, ~~~ Mzz ~~~ component \n';
    fprintf(FMzz,r1);fprintf(FMzz,r2);fprintf(FMzz,r3);
    fprintf(FMzz,r4);fprintf(FMzz,r5);fprintf(FMzz,r6);
[FMxx,mes]   = fopen(fullfile(outputFolder, sprintf('Mxx_hs_%d.arr', currentHs)), 'w');
    r1 = 'Eigenvalues, ~~~ Mxx ~~~ component \n';
    fprintf(FMxx,r1);fprintf(FMxx,r2);fprintf(FMxx,r3);
    fprintf(FMxx,r4);fprintf(FMxx,r5);fprintf(FMxx,r6);
[FMyy,mes]   = fopen(fullfile(outputFolder, sprintf('Myy_hs_%d.arr', currentHs)), 'w');
    r1 = 'Eigenvalues, ~~~ Myy ~~~ component\n';
    fprintf(FMyy,r1);fprintf(FMyy,r2);fprintf(FMyy,r3);
    fprintf(FMyy,r4);fprintf(FMyy,r5);fprintf(FMyy,r6);
[FMxy,mes]   = fopen(fullfile(outputFolder, sprintf('Mxy_hs_%d.arr', currentHs)), 'w');
    r1 = 'Eigenvalues, ~~~ Mxy ~~~ component \n';
    %r1 = '';
    fprintf(FMxy,r1);fprintf(FMxy,r2);fprintf(FMxy,r3);
    fprintf(FMxy,r4);fprintf(FMxy,r5);fprintf(FMxy,r6);
for jj=1:N
    %Mxz(200)
    fprintf(FMxz,'%16.16e', Mxz(jj));
    fprintf(FMxz,'\n');
    fprintf(FMyz,'%16.16e', Myz(jj));
    fprintf(FMyz,'\n');
    fprintf(FMzz,'%16.16e', Mzz(jj));
    fprintf(FMzz,'\n');
    fprintf(FMxx,'%16.16e', Mxx(jj));
    fprintf(FMxx,'\n');
    fprintf(FMyy,'%16.16e', Myy(jj));
    fprintf(FMyy,'\n');
    fprintf(FMxy,'%16.16e', Mxy(jj));
    fprintf(FMxy,'\n');
end;
%  M1= (M xz(5154)-Mxz(1))
%
%
%     M2= (M yz(5154)-Myz(1))
%
%
%     M3= (M zz(5154)-Mzz(1))
%
%
%     M4= (M xx(5154)-Mxx(1))
%
%
%     M5= (M yy(5154)-Myy(1))
%
%
%     M6= (Mxy(5154)-Mxy(1))
%
% Mxz(5154)
% Myz(5154)
% Mzz(5154)
% Mxx(5154)
% Myy(5154)
% Mxy(5154)

% Mxz(41)
% Myz(41)
% Mzz(41)
% Mxx(41)
% Myy(41)
% Mxy(41)
fclose(FMxz);
fclose(FMyz);
fclose(FMzz);
fclose(FMxx);
fclose(FMyy);
fclose(FMxy);
    end;  % End of model loop
end;  % End of hs loop



