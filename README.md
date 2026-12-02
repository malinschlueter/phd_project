#### Prerequisites

Installation of the the MMseqs2 programm. This is not a python package and therefor needs a seperate installation.

**How to install MMseqs2**
`
wget https://mmseqs.com/latest/mmseqs-linux-avx2.tar.gz
tar xvzf mmseqs-linux-avx2.tar.gz
export PATH=$(pwd)/mmseqs/bin/:$PATH
mmseqs version

cd mmseqs/bin
pwd # copy this path
nano ~/.bashrc # add "export PATH=$(pwd)/mmseqs/bin/:$PATH" at the end and set path to the path copied before
mschlue2@PZ-OK001:~/mmseqs/bin$ nano ~/.bashrc
mschlue2@PZ-OK001:~/mmseqs/bin$ 
`