#!/bin/csh

# set InputName = 
# set FilesPerJob = 400
# set FileStart = 1
# set FileEnd = 66389

echo "Particle PDG List:"
echo "+-2212    Proton"
echo "+-321     Kaon"
echo "+-211     Pion"
echo "  310     K0S"
echo "  333     Phi"
echo "+-3122    Lambda"
echo "+-3312    Xi"
echo "+-3334    Omega"

echo "Please enter particle A PDG:"
set A_PDG = "$<"
echo "Please enter particle B PDG:"
set B_PDG = "$<"

echo "Please enter DataName:"
echo "1: dAu_200_21"
echo "2: AuAu_19_19"
set DataNameIndex = "$<"
set DataName = "undefined"
if ($DataNameIndex == 1) then

    set DataName = "dAu_200_21"

else if ($DataNameIndex == 2) then

    set DataName = "AuAu_19_19"

endif

echo "Please enter which location:"
echo "SCHEME 1: /star/data01/pwg/svianping/output/output_*.root"
echo "SCHEME 2: /star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/HADD_T_*.root"
echo "SCHEME 3: /star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/HADDrA_*.root"
set InputNameIndex = "$<"


if ($InputNameIndex == 1) then

    set OutPutPath = "/star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/"
    cd /star/data01/pwg/svianping/output/
    set numFiles = `find . -maxdepth 1 -name "output_*.root" -type f | wc -l`

else if ($InputNameIndex == 2) then

    set InPutPath = "/star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/"
    cd $InPutPath
    set numFiles = `find . -maxdepth 1 -name "HADD_T_*.root" -type f | wc -l`

    rm -rf ZIP_File_*
    rm -rf log/
    rm sched*

    mkdir log/

endif

echo "If subtract splite & merge effect? 0:no , 1:yes"
set SLMEIndex = "$<"

echo "What kind of Cut?"
echo "0 : Default"
echo "1 : nHitFit >= 20"
echo "2 : PVz"
echo "3 : TPC nSigma"
echo "4 : High DCA"
set CutIndex = "$<"

echo "一共有文件数：$numFiles"

echo "Please enter merge how much .root into ONE:"
set FilesPerJob = "$<"

echo "Set Start and End? 0:no , 1:yes"
set Mode = "$<"

echo "If Sideband A? 0:no , 1:yes"
set If_SideBand_A = "$<"

echo "Recording Method? 0:normal , 1:yes"
echo "0:Normal, without efficiency correction, normal TH*D"
echo "1:With eta & pT effeciency correcction, dRap-Aets-ApT-Beta-BpT 5-D tree, similar as TH5D"
set RecordingMethod = "$<"

if ($Mode == 1) then

    echo "Please enter from which file:"
    set FileStart = "$<"

    echo "Please enter to which file:"
    set FileEnd = "$<"

else if ($Mode == 0) then

    echo "Please enter MAX files scan:"
    set FileStart = 0
    set FileEnd = "$<"

endif


if ($InputNameIndex == 1) then
    set ObvInputName = "/star/data01/pwg/svianping/output/output_"
    set ObvOutputName = "/star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/HADD_"
    set InputName = "output_"
    set OutputName = "HADD_"
    set OutputURL = "/star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/"
    rm -rf $OutPutPath
    mkdir $OutPutPath
    mkdir /star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/log/
else if ($InputNameIndex == 2) then
    set ObvInputName = "/star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/HADD_T_"
    set ObvOutputName = "/star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/HADDr_"
    set InputName = "HADD_T_"
    set OutputName = "HADDr_"
    set OutputURL = "/star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/"
else if ($InputNameIndex == 3) then
    set ObvInputName = "/star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/HADDrA_"
    set ObvOutputName = "/star/u/svianping/STAR_Files/RootFile/HADDrB_"
    set InputName = "HADDrA_"
    set OutputName = "HADDrB_"
    set OutputURL = "/star/u/svianping/STAR_Files/RootFile/"
else
    echo "Error INVALID location!"
    exit
endif


set MainDir=`pwd`


set numFiles = 1
@ numFiles = ( $FileEnd - $FileStart ) / $FilesPerJob

cd $OutPutPath
set i = 0
set j = 0
while ($i <= $numFiles)

    # set SubXml=sub.xml
    set SubXml="/star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/sub.xml"
    set RootList="/star/data01/pwg/svianping/MIX_"$A_PDG"_"$B_PDG"/sub_$i.list"
    if(-e $SubXml) rm $SubXml
    touch $SubXml
    if(-e $RootList) rm $RootList
    touch $RootList

    # print xml file
    echo \<\?xml version=\"1\.0\" encoding=\"utf-8\" \?\> >> $SubXml
    # echo \<job\> >> $SubXml
    echo \<job simulateSubmission =\"false\" maxFilesPerProcess =\"${FilesPerJob}\" fileListSyntax=\"xrootd\"\> >> $SubXml
    echo \<shell\>singularity exec \-e \-B /direct \-B /star \-B /afs \-B /gpfs \-B /sdcc/lustre02 /cvmfs/star\.sdcc\.bnl\.gov/containers/rhic_sl7\.sif\</shell\> >> $SubXml # For a9


    echo \<input URL=\"filelist:$RootList\" \/\> >> $SubXml
    echo \<command\> >> $SubXml
    echo "source setDEV2.csh" >> $SubXml
    echo rm $i\.log >> $SubXml
    # echo touch $i\.log >> $SubXml
    set ARM = " > "
    echo ll >> $SubXml
    echo echo \"000000000000000000000000000000000000000\" >> $SubXml
    # echo set midname = \"$InputName\" >> $SubXml
    echo set outmidname = \"$OutputName\" >> $SubXml
    echo set DataName = \"$DataName\" >> $SubXml
    set Jnum = 0
    @ Jnum = $FileStart + $i * $FilesPerJob
    echo set StartFileIndex = $Jnum >> $SubXml
    @ Jnum = $FileStart + ( $i + 1 ) * $FilesPerJob - 1
    echo set EndFileIndex = $Jnum >> $SubXml
    echo set OutputFileIndex = $i >> $SubXml
    echo set A_PDG = $A_PDG >> $SubXml
    echo set B_PDG = $B_PDG >> $SubXml
    set LeftBrackets = "\("
    set RightBrackets = "\)"
    set Quo = '\"'
    # echo root4star \-b MixEvent\.C$LeftBrackets$Quo\$midname$Quo,\$StartFileIndex,\$EndFileIndex,\$OutputFileIndex,$Quo\$outmidname$Quo,\$A_PDG,\$B_PDG$RightBrackets >> $SubXml
    # echo root \-b MixEvent\.C$LeftBrackets$Quo\$midname$Quo,\$StartFileIndex,\$EndFileIndex,\$OutputFileIndex,$Quo\$outmidname$Quo,\$A_PDG,\$B_PDG,0,$SLMEIndex,$CutIndex$RightBrackets >> $SubXml
    # echo root \-b MM\.C$LeftBrackets$Quo\$midname$Quo,$Quo\$DataName$Quo,\$StartFileIndex,\$EndFileIndex,\$OutputFileIndex,$Quo\$outmidname$Quo,\$A_PDG,\$B_PDG,0,$SLMEIndex,$CutIndex$RightBrackets >> $SubXml
    # echo ./MM \"$InputName\" \"$DataName\" \$StartFileIndex \$EndFileIndex \$OutputFileIndex \"$OutputName\" $A_PDG $B_PDG 0 $SLMEIndex $CutIndex >> $SubXml
    echo ./MM \"\$FILELIST\" \"$DataName\" \$OutputFileIndex \"$OutputName\" $A_PDG $B_PDG 0 $SLMEIndex $If_SideBand_A $RecordingMethod $CutIndex >> $SubXml
    # echo root4star \-b MixEventTest\.C$LeftBrackets$Quo\$midname$Quo,\$StartFileIndex,\$EndFileIndex,\$OutputFileIndex,$Quo\$outmidname$Quo,\$A_PDG,\$B_PDG$RightBrackets >> $SubXml
    echo ls  >> $SubXml
    echo \</command\> >> $SubXml

    echo \<ResourceUsage\> >> $SubXml
    # echo \<Memory\> >> $SubXml
    # echo \<MinMemory\>5\</MinMemory\> >> $SubXml
    # echo \<MaxMemory\>100\</MaxMemory\> >> $SubXml
    # echo \</Memory\> >> $SubXml
    # echo \<StorageSpace\> >> $SubXml
    # echo \<MinStorage\>100\</MinStorage\> >> $SubXml
    # echo \<MaxStorage\>200\</MaxStorage\>  >> $SubXml
    # echo \</StorageSpace\> >> $SubXml
    echo \<Priority\>75\</Priority\> >> $SubXml
    echo \</ResourceUsage\> >> $SubXml


    # echo \<File\>file:/star/u/svianping/STAR\_Files/RootFile/HADDr\_xml\.C\</File\> >> $SubXml
    @ k = 0
    while ($k < $FilesPerJob)
        @ j = $FileStart + $i * $FilesPerJob + $k
        if ($j > $FileEnd) then
            break
        endif

        set FileName = $ObvInputName$j".root"
        if (-e $FileName) then
            # echo \<File\>file:$FileName\</File\> >> $SubXml
            echo file:$FileName >> $RootList
            # echo \<input URL=\"file:$FileName\" \/\> >> $SubXml
        endif

        @ k = $k + 1
    end

    echo \<SandBox installer=\"ZIP\"\> >> $SubXml
    echo \<Package name=\"ZIP\_File\_$i\"\> >> $SubXml
    # set MixEventPWD = "/star/u/svianping/STAR_Files/RootFile/mixevent/MixEvent.C"
    # set MixEventPWD = "/star/u/svianping/STAR_Files/RootFile/mixevent/MM.C"
    set MixEventPWD = "/star/u/svianping/STAR_Files/RootFile/mixevent/MM"
    # set MixEventPWD = "/star/u/svianping/STAR_Files/RootFile/mixevent/MixEventTest.C"
    echo \<File\>file:$MixEventPWD\</File\> >> $SubXml
    set SourceFilePWD = "/star/u/svianping/STAR_Files/KFParticle4Lambda/setDEV2.csh"
    echo \<File\>file:$SourceFilePWD\</File\> >> $SubXml

    echo \</Package\> >> $SubXml
    echo \</SandBox\> >> $SubXml
    echo \<stdout URL=\"file:/star/data01/pwg/svianping/MIX\_$A_PDG\_$B_PDG/log/script\_$i\.out\" /\> >> $SubXml
    echo \<output fromScratch=\"$i.log\" toURL=\"file:$OutputURL\" /\> >> $SubXml
    set HC = "H_"
    set TC = "T_"
    if ($If_SideBand_A == 0) then
        echo \<output fromScratch=\"$OutputName$HC$i\.root\" toURL=\"file:$OutputURL\" /\> >> $SubXml
        echo \<output fromScratch=\"$OutputName$TC$i\.root\" toURL=\"file:$OutputURL\" /\> >> $SubXml
    else
        echo \<output fromScratch=\"$OutputName$HC${i}\_SideBandA\.root\" toURL=\"file:$OutputURL\" /\> >> $SubXml
        echo \<output fromScratch=\"$OutputName$TC${i}\_SideBandA\.root\" toURL=\"file:$OutputURL\" /\> >> $SubXml
    endif
    
    echo \</job\> >> $SubXml

    star-submit-beta $SubXml

    echo "submitted"$i"/"$numFiles
    # rm -rf /star/u/svianping/STAR_Files/RootFile/sub/ZIP*
    # rm -rf /star/u/svianping/STAR_Files/RootFile/sub/sch*
    # rm -rf /star/u/svianping/STAR_Files/RootFile/sub/sub.xml
    # echo "Delate submit files"
    @ i = $i + 1
end

echo This is $A_PDG - $B_PDG Corralation