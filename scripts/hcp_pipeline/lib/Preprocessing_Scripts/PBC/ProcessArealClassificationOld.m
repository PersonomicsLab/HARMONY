function [ output_args ] = ProcessArealClassification(Raw,Joined,JoinedFC,RawFC,RobustJoinedOutput,VA,midthickness,hemisphereword,wbcommand)
%  #Find number of clusters for each area, if Joined > Raw, then mask out Joined from all areas and insert Joined into the correct area location.  Also, check for overlap between Joined areas and mask out any overlapping vertices

Raw=ciftiopen(Raw,wbcommand);
Joined=ciftiopen(Joined,wbcommand);
JoinedFC=ciftiopen(JoinedFC,wbcommand);
RawFC=ciftiopen(RawFC,wbcommand);
VA=ciftiopen(VA,wbcommand);

Output=Raw;

%PassList=[];

for i=1:size(Raw.cdata,2)
    disp(['area=' num2str(i)]);
    %if (max(RawFC.cdata(RawFC.cdata(:,i)>0,i))-min(RawFC.cdata(RawFC.cdata(:,i)>0,i))) > (max(JoinedFC.cdata(JoinedFC.cdata(:,i)>0,i))-min(JoinedFC.cdata(JoinedFC.cdata(:,i)>0,i)))
    if length(unique(RawFC.cdata(:,i))) > length(unique(JoinedFC.cdata(:,i)))
        %test if this area breaks another area
        tempout=Joined;
        tempout.cdata=Joined.cdata .* repmat(~Joined.cdata(:,i),1,size(Raw.cdata,2));
        tempout.cdata(:,i)=Joined.cdata(:,i);
        ciftisave(tempout, [RobustJoinedOutput '_temp1.dscalar.nii'], wbcommand);
        system([wbcommand ' -cifti-find-clusters ' RobustJoinedOutput '_temp1.dscalar.nii 0.99 25 0.99 125 COLUMN ' RobustJoinedOutput '_temp2.dscalar.nii -' hemisphereword '-surface ' midthickness]);
        checkbreakclusters=ciftiopen([RobustJoinedOutput '_temp2.dscalar.nii'],wbcommand);
        %checkbreakclusters.cdata=checkbreakclusters.cdata.*(RawFC.cdata>0);
        %broken=0;
        %correspondence=-1*ones(max(RawFC.cdata(:,i)),1);
        %for v=1:size(Raw.cdata,1)
        %    if RawFC.cdata(v,i)~=0
        %        correspondence(RawFC.cdata(v,i))=JoinedFC.cdata(v,i);
        %    end
        %end
        %ratios=inf*ones(max(JoinedFC.cdata(:,i)),1,'single');
        joinedarea=sum(VA.cdata(JoinedFC.cdata(:,i)>0));
        %disp(['joinedarea=' num2str(joinedarea)]);
        %for c=1:length(correspondence)
        correspondence=unique(RawFC.cdata(RawFC.cdata(:,i)>0,i));
        for c=1:length(correspondence)
            %rawarea=sum(VA.cdata(RawFC.cdata(:,i)==c));
            rawareapiece=sum(VA.cdata(RawFC.cdata(:,i)==correspondence(c)));
            %disp(['rawarea=' num2str(rawarea)]);
            %joinedarea=sum(VA.cdata(JoinedFC.cdata(:,i)==correspondence(c)));
            if joinedarea~=0 && rawareapiece~=0
                %ratios(correspondence(c))=min(ratios(correspondence(c)),rawarea/joinedarea);
                %ratios(c)=rawarea/joinedarea;
                rawareapiecess(c)=rawareapiece;
            end
        end
        %arearatio=max(ratios(~isinf(ratios)));
        rawarea=sum(rawareapiecess);
        ratios=rawareapiecess./repmat(rawarea,1,length(rawareapiecess));
        sortedratios=sort(ratios,'descend');
        arearatio=sortedratios(2);
        clear rawareapiecess
        %disp(['arearatio=' num2str(arearatio)]);
        broken=0;
        for j=1:size(Raw.cdata,2)
            %disp(['otherarea=' num2str(j)]);
            if i~=j
                if length(unique(checkbreakclusters.cdata(:,j))) > length(unique(JoinedFC.cdata(:,j)))
                    %correspondence2=-1*ones(max(checkbreakclusters.cdata(:,i)),1);
                    C=1;
                    %otheratios=[];
                    %otherjoinedarea=sum(VA.cdata(checkbreakclusters.cdata(:,j)>0));
                    %disp(['otherjoinedarea=' num2str(otherjoinedarea)]);
                    %for v=1:size(Raw.cdata,1)
                    %    if checkbreakclusters.cdata(v,i)~=0
                    %        correspondence2(checkbreakclusters.cdata(v,i))=JoinedFC.cdata(v,i);
                    %    end
                    %end
                    %for c=1:length(correspondence2)
                    correspondence2=unique(checkbreakclusters.cdata(checkbreakclusters.cdata(:,j)>0,j));
                    for c=1:length(correspondence2)
                    %for parent=1:max(JoinedFC.cdata(:,j))
                        %for piece=1:max(checkbreakclusters.cdata(:,i))
                            %if correspondence2(piece)==parent
                                %piecearea=sum(VA.cdata(checkbreakclusters.cdata(:,i)==piece));
                                piecearea=sum(VA.cdata(checkbreakclusters.cdata(:,j)==correspondence2(c)));
                                %disp(['piecearea=' num2str(piecearea)]);
                                %joinedarea=sum(VA.cdata(JoinedFC.cdata(:,i)==correspondence2(piece)));
                                %disp(['otheratio=' num2str(piecearea/otherjoinedarea)]);
                                %if arearatio < piecearea/joinedarea
                                    %broken=1;
                                    %disp(['area ' num2str(i) ' would break area ' num2str(j)]);
                                    %break;
                                %end
                                %otheratios(c)=piecearea/otherjoinedarea;
                                pieces(C)=piecearea;
                                C=C+1;
                            %end
                        %end
                        %if broken
                            %break;
                        %end
                    end
                    %if ~isempty(otheratios)
                    if ~isempty(pieces)
                        otherjoinedarea=sum(pieces);
                        %disp(['otherjoinedarea=' num2str(otherjoinedarea)]);
                        otheratios=pieces./repmat(otherjoinedarea,1,length(pieces));
                        sortedotheratios=sort(otheratios,'descend');
                        if length(sortedotheratios)>1
                            %disp(['otheratio=' num2str(sortedotheratios(2))]);
                            if arearatio < sortedotheratios(2)
                                broken=1;
                                disp(['joinedarea=' num2str(joinedarea)]);
                                disp(['arearatio=' num2str(arearatio)]);
                                disp(['otherjoinedarea=' num2str(otherjoinedarea)]);
                                disp(['otheratio=' num2str(sortedotheratios(2))]);
                                disp(['area ' num2str(i) ' would break area ' num2str(j)]);
                                clear pieces
                                break;
                            end
                        end
                        clear pieces
                    end
                end
            end
            %if broken
                %break;
            %end
        end
        
        if ~broken
            tempmask=repmat(~Joined.cdata(:,i),1,size(Raw.cdata,2));
            Output.cdata=Output.cdata.*tempmask;
            Output.cdata(:,i)=Joined.cdata(:,i);
            %tempcifti=Raw;
            %tempcifti.cdata=Raw.cdata.*tempmask;
            %tempcifti.cdata(:,i)=Joined.cdata(:,i);
            %Raw=tempcifti;
            %tempcifti.cdata=Joined.cdata.*tempmask;
            %tempcifti.cdata(:,i)=Joined.cdata(:,i);
            %Joined=tempcifti;
            %tempcifti.cdata=JoinedFC.cdata.*tempmask;
            %tempcifti.cdata(:,i)=JoinedFC.cdata(:,i);
            %JoinedFC=tempcifti;
            %tempcifti.cdata=RawFC.cdata.*tempmask;
            %tempcifti.cdata(:,i)=JoinedFC.cdata(:,i);
            %RawFC=tempcifti;
            %TODO: zero the separated piece?
        end
        %if broken==0
        %    if (arearatio > bestratio)
        %        bestratio=arearatio;
        %        bestarea=i;
        %    end
        %end


        %JoinedinvROI=Joined.cdata(:,i)~=1;
        %Output.cdata=Output.cdata.*repmat(JoinedinvROI,1,size(Raw.cdata,2));
        %Output.cdata(:,i)=Joined.cdata(:,i);
        %PassList=[PassList i];
    end
end


    %if ~isempty(PassList)
    %    JoinedSum=sum(Joined.cdata(:,PassList),2);
    %    JoinedOverlapROI=JoinedSum<=1;
    %else
    %    JoinedOverlapROI=ones(size(Raw.cdata,1));
    %end

    %Output.cdata=Output.cdata.*repmat(JoinedOverlapROI,1,size(Raw.cdata,2));
    %if bestarea == 0
    %    disp('no best area found, done');
    %    break;
    %else
    %    disp(['selected area ' num2str(bestarea)]);
    %    tempmask=repmat(~Joined.cdata(:,bestarea),1,size(Raw.cdata,2));
    %    Output.cdata=Output.cdata.*tempmask;
    %    Output.cdata(:,bestarea)=Joined.cdata(:,bestarea);
    %    tempcifti=Raw;
    %    tempcifti.cdata=Raw.cdata.*tempmask;
    %    tempcifti.cdata(:,bestarea)=Joined.cdata(:,bestarea);
    %    Raw=tempcifti;
    %    tempcifti.cdata=Joined.cdata.*tempmask;
    %    tempcifti.cdata(:,bestarea)=Joined.cdata(:,bestarea);
    %    Joined=tempcifti;
    %    tempcifti.cdata=JoinedFC.cdata.*tempmask;
    %    tempcifti.cdata(:,bestarea)=JoinedFC.cdata(:,bestarea);
    %    JoinedFC=tempcifti;
    %    tempcifti.cdata=RawFC.cdata.*tempmask;
    %    tempcifti.cdata(:,bestarea)=JoinedFC.cdata(:,bestarea);
    %    RawFC=tempcifti;
    %end

unix(['rm ' RobustJoinedOutput '_temp1.dscalar.nii']);
unix(['rm ' RobustJoinedOutput '_temp2.dscalar.nii']);

ciftisave(Output,[RobustJoinedOutput '.dscalar.nii'],wbcommand);
end

