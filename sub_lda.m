function [ new_group, L] = sub_lda(Xnew,Xtrain,classmarker,prior)

%  SUB_LDA Linear Discriminant Analysis for ECVA function
%
%  Input:
%  Xnew: double array containing the new samples to be classified
%  Xtrain: double array containing the calibration samples
%  classmarker (column vector): contains the group information (you can use all sorts of
%           groupnames: numbers, strings etc.). The code locates the unique
%           values and makes groups accordingly with numbers starting from 1.
%  prior [optional]: prior probability for each group; e.g. [0.25 0.25 0.50]
%                    set to [] or omit if equal probabilities are to be used
%
%  Output:
%  new_group: the groups assigned to the samples in Xnew
%
%  new_group = sub_lda(Xnew,Xtrain,classmarker,prior);
%  Example: 
%  new_group = sub_lda(Xnew,Xtrain,classmarker,[0.25 0.25 0.5]);

%18-10-02 AAR Made serious changes, making the code more readible and more
%              efficient

if nargin == 4
    if sum(prior) ~= 1
        disp('The priors do not sum to one');
    end
end

n = size(Xtrain,1);

% classmarker = repnum( classmarker);
[ classmarkerUnique, j] = sortrows( fjernlike( classmarker));
noofgroups = length( classmarkerUnique);

if nargin <= 3 || isempty(prior)
    prior = ones(1,noofgroups)/noofgroups;
end

noofgroups = length(classmarkerUnique);

% Initialize and calculate Swithin
Swithin = zeros( size( Xtrain, 2), size( Xtrain, 2));
for i = 1:noofgroups
    id = classmarker == classmarkerUnique( i);
    Stemp = cov( Xtrain( id, :) ) * ( sum( id) - 1); %classmarker == ix{i},:))*(N{i}-1);  
    Swithin = Swithin + Stemp;
    x_average( i, :) = mean( Xtrain( id, :), 1); %181002 AAR Added the ",1" in case there is only one sample for this class
end

%280916 AAR As the Swithin sometimes is of a rank lower than the number of
%            rows and columns
if rank( Swithin) < min( size( Swithin) )
    cor = 1;
else
    cor = 0;
end

L = zeros( size( Xnew, 1), noofgroups);
for i = 1:size(Xnew,1)
    for j = 1:noofgroups
        L( i, j) = log( prior(j)) - 0.5 * ( Xnew( i, :) - x_average( j, :)) * ...
            pinv( Swithin) * ( Xnew( i, :) - x_average( j, :))' + log( det( Swithin) + cor);
    end
end

L = zeros( size( Xnew, 1), noofgroups);
cor = log( det( Swithin) + cor);
for i = 1:noofgroups
    xtemp = cen_std( Xnew, x_average( i, :) );
    L( :, i) = log( prior(i)) - 0.5 * sum( xtemp .* ( pinv( Swithin) * xtemp')', 2) + cor;
end

[ ~, new_group] = max( L, [], 2);

% END sub_lda ==========


% if isnumeric(classmarker)
%     classmarkerUnique=unique(classmarker);
% 	ix_class=NaN*ones(n,1);
% 	for j=1:length(classmarkerUnique)
%         for i=1:n
%             ixtemp(i)=eq(classmarker(i,:),classmarkerUnique(j,:));
%         end
%         ix{j}=find(ixtemp==1)';
%         N{j}=length(ix{j});
%         ix_class(ix{j})=j;
% 	end
% 	classmarker=ix_class;
% else
% 	classmarkerUnique=unique(classmarker,'rows');
% 	ix_class=NaN*ones(n,1);
% 	for j=1:length(classmarkerUnique)
%         for i=1:n
%             ixtemp(i)=strcmp(classmarker(i,:),classmarkerUnique(j,:));
%         end
%         ix{j}=find(ixtemp==1)';
%         N{j}=length(ix{j});
%         ix_class(ix{j})=j;
% 	end
% 	classmarker=ix_class;
% end
