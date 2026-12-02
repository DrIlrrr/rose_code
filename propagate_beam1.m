
clear all; close all; clc;
make_path
ifig=1;
%%
% beam_1=dlmread(['/Users/drilrrr/Desktop/nicola/beams/ideal_beam/Qe_19300Pc_pulseE_1_STOKES_0_0_1/cain_tmp/exp.dat'],'',0,0);%read electrons from cain
% beam_2=dlmread(['/Users/drilrrr/Desktop/nicola/beams/ideal_beam/Qe_19300Pc_pulseE_1_STOKES_0_0_1/photon_data_plots/photons_data.dat'],'',0,0);%read photons from cain
beam_1=dlmread([pwd '/marcello_beam.dat'],'',1,0);%read electrons from cain
beam_2=dlmread([pwd '/marcello_beam.dat'],'',1,0);%read electrons from cain

beam_1(:,4)=-beam_1(:,4);


%% create a second beam as the reflection of first one
% beam_2=beam_1;
beam_2(:,4)=5.*beam_2(:,4)+12e-3;
% make second beam fully mirrored
%  beam_2(:,9)=-beam_2(:,9);
%  beam_2(:,10)=-beam_2(:,10);
% beam_2(:,5)=-beam_2(:,5);
% beam_2(:,6)=-beam_2(:,6);
beam_2(:,11)=-beam_2(:,11);% thay a propagate face to face


%% put beams around z=0
beam_1(:,4)=beam_1(:,4)-max(beam_1(:,4));
beam_2(:,4)=beam_2(:,4)-min(beam_2(:,4));


    %% Found a limits for greed
    [x_max,x_min,y_max,y_min,z_max,z_min,l_max]=findind_min_max_of_grid(beam_1,beam_2);

%%
nz_bin=51;
nx_bin=21;
ny_bin=21;
delta_x=(x_max-x_min)/nx_bin;
delta_y=(y_max-y_min)/ny_bin;
delta_z=(z_max-z_min)/nz_bin;

for L=0:2*l_max/nz_bin:l_max
[beam_1]=beam_drift(beam_1,L);
[beam_2]=beam_drift(beam_2,-L);


figure(ifig)
ifig=ifig+1;
hold on
 scatter3(beam_1(:,6),beam_1(:,4),beam_1(:,5),repmat(10,numel(beam_1(:,6)),1),beam_1(:,8),'filled')
% colormap('summer')
  scatter3(beam_2(:,6),beam_2(:,4),beam_2(:,5),repmat(10,numel(beam_1(:,6)),1),'filled')
% colormap('autumn')
hold off
%to have a real delta_xyz on a plot as grid
%      ax = gca;
%      ax.XTick = [y_min:delta_y:y_max];
%      ay = gca;
%      ay.YTick = [z_min:delta_z:z_max];
%      az = gca;
%      az.ZTick = [x_min:delta_x:x_max];
% zlim([x_min x_max])
% xlim([y_min y_max])
% ylim([z_min z_max])
view(90,-1);
xlabel('Y')
ylabel('Z')
zlabel('X')

%  stop
end

