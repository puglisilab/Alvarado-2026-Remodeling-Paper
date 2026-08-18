%Load ttotal and states

lifetimes_blue = [];
lifetimes_blue_first = [];
lifetimes_blue_subs = [];
intensities_blue = [];
intensities_blue_first = [];
intensities_blue_subs = [];
intensities_blue_trimmed = [];
intensities_blue_first_trimmed = [];
intensities_blue_subs_trimmed = [];
[r, c] = size(states);
nmol = (c-1)/3;
t = ttotal(:,1);
num_events = [];

for n = 1:nmol
    vec = (states(:,n*3+1))';
    if max(vec) == 0
    else
        p = 1;
        f = 0;
        while p < r
            start_index = find(vec == 1, 1, 'first');
            if isempty(start_index) == 0
                vec(1:(start_index-1)) = 2;
                end_index = find(vec == 0, 1, 'first');
                
                lifetime = t(end_index-1) - t(start_index);
                lifetimes_blue = [lifetimes_blue lifetime];
                intensities_blue = [intensities_blue ttotal(start_index:end_index-1, 3*n+1)'];
                if p == 1
                    lifetimes_blue_first = [lifetimes_blue_first lifetime];
                    intensities_blue_first = [intensities_blue_first ttotal(start_index:end_index-1, 3*n+1)'];
                elseif p~=1
                    lifetimes_blue_subs = [lifetimes_blue_subs lifetime];
                    intensities_blue_subs = [intensities_blue_subs ttotal(start_index:end_index-1, 3*n+1)'];
                end
                
                vec(1:end_index) = 2;
                p = end_index;
                f = f + 1;
                
                
            else
                p = r;
                num_events = [num_events, f];
            end
        end
    end
end


time_between_events = [];
time_between_1to2 = [];
time_between_after_2 = [];
for n = 1:nmol
    vec = (states(:,n*3+1))';
    if max(vec) == 0
    else
        p = 1;
        while p < r
            start_index = find(vec == 0, 1, 'first');
            if isempty(start_index) == 0
                vec(1:(start_index-1)) = 2;
                end_index = find(vec == 1, 1, 'first');
                arrivaltime = t(end_index-1) - t(start_index);
                time_between_events = [time_between_events arrivaltime];
                if p == 1
                    time_between_1to2 = [time_between_1to2 arrivaltime];
                elseif p ~=1 
                    time_between_after_2 = [time_between_after_2 arrivaltime];
                end
                vec(1:end_index) = 2;
                p = end_index;
            else
                p = r;
                
            end
        end
    end
end
 
intensities_blue_trimmed = intensities_blue;
intensities_blue_trimmed(intensities_blue_trimmed>1.2) = [];
intensities_blue_trimmed(intensities_blue_trimmed<0) = [];

intensities_blue_first_trimmed = intensities_blue_first;
intensities_blue_first_trimmed(intensities_blue_first_trimmed>1.2) = [];
intensities_blue_first_trimmed(intensities_blue_first_trimmed<0) = [];

intensities_blue_subs_trimmed = intensities_blue_subs;
intensities_blue_subs_trimmed(intensities_blue_subs_trimmed>1.2) = [];
intensities_blue_subs_trimmed(intensities_blue_subs_trimmed<0) = [];

X = linspace(-0.2,1.2, 51);
N = size(intensities_blue_trimmed);
Y = histcounts(intensities_blue_trimmed,X);
Y_norm = Y(1,:)/N(1,2);
X_bin = (X(1:50) + X(2:51) ) ./2;

X = linspace(-0.2,1.2, 51);
N = size(intensities_blue_first_trimmed);
Y_first = histcounts(intensities_blue_first_trimmed,X);
Y_norm_first = Y_first(1,:)/N(1,2);
X_bin_first = (X(1:50) + X(2:51) ) ./2;

X = linspace(-0.2,1.2, 51);
N = size(intensities_blue_subs_trimmed);
Y_subs = histcounts(intensities_blue_subs_trimmed,X);
Y_norm_subs = Y_subs(1,:)/N(1,2);
X_bin_subs = (X(1:50) + X(2:51) ) ./2;

[P_lifetime_Cy5 X_lifetime_Cy5] = cdfcalc(lifetimes_blue);
P_lifetime_Cy5(1) = [];

[P_lifetime_Cy5_first X_lifetime_Cy5_first] = cdfcalc(lifetimes_blue_first);
P_lifetime_Cy5_first(1) = [];

[P_lifetime_Cy5_subs X_lifetime_Cy5_subs] = cdfcalc(lifetimes_blue_subs);
P_lifetime_Cy5_subs(1) = [];

[P_time_between_Cy5 X_time_between_Cy5] = cdfcalc(time_between_events);
P_time_between_Cy5(1) = [];

[P_time_between_1to2_Cy5 X_time_between_1to2_Cy5] = cdfcalc(time_between_1to2);
P_time_between_1to2_Cy5(1) = [];

[P_time_between_after2_Cy5 X_time_between_after2_Cy5] = cdfcalc(time_between_after_2);
P_time_between_after2_Cy5(1) = [];


%[y2 x2]=ecdf(arrivaltimes_blue_all_events)
clear number_of_states start_index FRET_normalized h lifetime on_indeces on_indeces_shift xlim_sublopt_1 xlim_sublopt_2 ylim_sublopt_1 ylim_sublopt_2
clear n k end_index p computeblue leftboundary rightboundary nmol r c button x y SIGMA SIGMAHAT MUHAT BKG answ indexes states_local t vec
 