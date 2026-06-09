function outputMatrix=fcAreasGridZeroReplacer_v6_1(inputMatrix,degradation,extension)
% This function fills in zeros in an incomplete matrix with average values, extending out from the available data
%%
% v6.1 12/10/08 inital

persistent inputMatrixExtended Al Bindexs Aindmat Bindmat ANeighbors AtoChange

[a,b]=size(inputMatrix);
ae=a+(2*extension);
be=b+(2*extension);
inputMatrixExtended=zeros(ae,be,'single');
inputMatrixExtended(1+extension:end-extension,1+extension:end-extension)=inputMatrix;
while length(find(inputMatrixExtended(1+extension:end-extension,1+extension:end-extension)==0))>0
	Al=~inputMatrixExtended;
	Al(Al~=1)=0;
	Al(1,:)=0;
	Al(:,1)=0;
	Al(:,end)=0;
	Al(end,:)=0;
	Aind=find(Al);
	Bindexs=[ae ae+1 1 -ae+1 -ae -ae-1 -1 ae-1];
	Aindmat=repmat(Aind,1,8);
	Bindmat=repmat(Bindexs,size(Aind,1),1);
	ANeighbors=Aindmat+Bindmat;
	AtoChange=find(mean(inputMatrixExtended(ANeighbors),2));
	for i=1:size(AtoChange,1)
		inputMatrixExtended(Aind(AtoChange(i)))=degradation*mean(inputMatrixExtended(ANeighbors(AtoChange(i),inputMatrixExtended(ANeighbors(AtoChange(i),:))~=0)));
	end
end
outputMatrix=inputMatrixExtended(1+extension:end-extension,1+extension:end-extension);
