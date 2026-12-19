# XC installation scripts for Linux operating system

### Note: Open MPI initialization issue on Ubuntu 26.04

On Ubuntu 26.04, applications using Open MPI 5.0.10 may hang during `MPI_Init()`. This issue is related to hwloc 2.13.0, whose GL component can block while attempting to connect to an X11 display, particularly in Wayland or headless environments.

A workaround is to disable the hwloc GL component by setting the following environment variable **before importing XC**:

```python
import os
os.environ.setdefault("HWLOC_COMPONENTS", "-gl")

import xc
```

This prevents hwloc from loading the problematic GL component while preserving its normal hardware topology detection functionality.

The issue is addressed upstream in hwloc 2.14, where the GL component is disabled by default. Once the hwloc libraries are upgraded to 2.14 version in Ubuntu 26.04 this workaroud could be removed everywhere. For the time being it has been added to the verification tests that needed it.

## Dependencies
Depending on the various distribution out there we gone provide scripts to install the needed dependency packages needed to compile XC.

### Note: Windows Subsystem for Linux
If you are running in Windows Subsystem for Linux, launch your WSL terminal and install python3 and make sure it is the default on your system. Then close all your terminals and launch it again to continue the installation process.

``` console
sudo apt-get install -y python3 python-is-python3
#
```

#### Ubuntu Noble (Ubuntu 24.04)

- packages_install_ubuntu_24.04.sh
- https://github.com/xcfem/xc/blob/master/install/packages_install_ubuntu_24.04.sh
```console
wget https://raw.githubusercontent.com/xcfem/xc/master/install/packages_install_ubuntu_24.04.sh
sudo bash packages_install_ubuntu_24.04.sh
#
```

#### Ubuntu Focal Fossa (Ubuntu 20)

- packages_install_ubuntu_focal_fossa.sh
- https://github.com/xcfem/xc/blob/master/install/packages_install_ubuntu_focal_fossa.sh
```console
wget https://raw.githubusercontent.com/xcfem/xc/master/install/packages_install_ubuntu_focal_fossa.sh
sudo bash packages_install_ubuntu_focal_fossa.sh
#
```


#### Debian Stretch 

- packages_install_debian_stretch.sh
- https://github.com/xcfem/xc/blob/master/install/old/packages_install_debian_stretch.sh
```console
wget https://raw.githubusercontent.com/xcfem/xc/master/install/old/packages_install_debian_stretch.sh
sudo bash packages_install_debian_stretch.sh
#
```

#### Ubuntu Bionic Beaver (Ubuntu 18)

- packages_install_ubuntu_bionic.sh
- https://github.com/xcfem/xc/blob/master/install/old/packages_install_ubuntu_bionic.sh
```console
wget https://raw.githubusercontent.com/xcfem/xc/master/install/old/packages_install_ubuntu_bionic.sh
sudo bash packages_install_ubuntu_bionic.sh
#
```


## Compile XC
All this is done in the following script.

- xc_code_install.sh
- https://github.com/xcfem/xc/blob/master/install/xc_code_install.sh
```console
wget https://raw.githubusercontent.com/xcfem/xc/master/install/xc_code_install.sh
bash xc_code_install.sh
#
```
