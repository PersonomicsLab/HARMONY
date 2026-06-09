function [rmask] = rmaskmaker(fixmask,qcmask)

% this function accepts a fixmask (typically gonna be a mask that just
% skips frames at the beginning of runs), and a qcmask that presumably
% masks out additional frames beyond those of the fixmask

% find the frames that were removed by QC
gapmask=fixmask-qcmask;

if nnz(gapmask)==0
    fprintf('No frames eliminated by QC mask, no randomization possible.\n');
    rmask=qcmask;
else
    
    gapframes=find(gapmask);
    
    
    % figure out how many chunks of masked out data there are
    gapdiff=diff(gapframes);
    numchunks=nnz(gapdiff>1)+1;
    
    % now identify the sizes of the chunks
    chunksize=zeros(numchunks,1);
    chunknum=1;
    chunksize(chunknum,1)=1;
    for i=1:size(gapdiff,1)
        if gapdiff(i)==1 % we're in the same chunk of data
            chunksize(chunknum,1)=chunksize(chunknum,1)+1;
        else % move to the next chunk of data
            chunknum=chunknum+1;
            chunksize(chunknum,1)=chunksize(chunknum,1)+1;
        end
    end
    
    % build a check to error out if gaps aren't identified properly
    if (sum(chunksize,1) ~= nnz(gapframes))
        error('Not identifying masked frame chunks for rmasks correctly.');
    end
    
    % now we have an array of the size bites to take out of the fixmask to form randmized qcmasks
    sortedchunks=sort(chunksize,'descend');
    
    % now create a randomized qcmask, adding chunks of zeros to the fixmask
    rmask=fixmask;
    for i=1:numchunks
        inserting=1;
        insertcount=0;
        while inserting
            insertcount=insertcount+1;
            clear tryframe openframes;
            tryframe=ceil(rand*size(rmask,1));
            if (tryframe+sortedchunks(i,1)-1) <= size(rmask,1) % can't go past the end of the mask
                openframes=nnz(rmask(tryframe:(tryframe+sortedchunks(i,1)-1))); % how many frames are non-zeroed
                if openframes==sortedchunks(i,1) % if all frames in the chunk are non-zeroed, zero them and move on
                    rmask(tryframe:(tryframe+sortedchunks(i,1)-1))=0;
                    inserting=0;
                end
            end
            if insertcount>1000
                fprintf('Got stuck. Not able to randomize... going to MAKERMASK - using ~fixmask of QCmask as the mask to randomize\n');
                xmask=makeRMASK(qcmask(~~fixmask));
                rmask=zeros(numel(fixmask),1);
                xcount=1;
                for x=1:numel(fixmask)
                    if fixmask(x)
                        rmask(x)=xmask(xcount);
                        xcount=xcount+1;
                    end
                end
                if (nnz(rmask) ~= nnz(qcmask))
                    error('rmask not properly formed, num frames ~= qcmask.');
                end
                return;
            end
        end
    end
    
    if (nnz(rmask) ~= nnz(qcmask))
        error('rmask not properly formed, num frames ~= qcmask.');
    end
end
