---
# Feel free to add content and custom Front Matter to this file.
# To modify the layout, see https://jekyllrb.com/docs/themes/#overriding-theme-defaults

layout: default
---

## Installation

StRym has two supported methods for installation: manual and Docker.

### Manual

StRym requires a Unix environment to run. For Windows users, this means you must install WSL. Ubuntu is the preferred distribution for the rest of the steps.

#### Windows

1. Open PowerShell as an administrator and run `wsl --install -d Ubuntu`.
2. Restart your computer when asked. Wait for Ubuntu to launch, and then create a username and password. Close the window.
3. Reopen PowerShell as admin and run `wsl -l -v` to verify the installed version. Ubuntu must be listed with version **2**. If not, run `wsl --set-version Ubuntu 2`.
4. Run `wsl -d Ubuntu -u root` to enter the WSL shell as root. Execute the following steps inside of this environment.

#### All Platforms

If you are running Windows, complete the above steps first. No extra configuration is needed for Linux or macOS.

1. Clone the git repository at [https://github.com/elyzk/StRym].
1. If you do not have git installed, install it from [https://git-scm.com/install/].
1. Run `git clone https://github.com/elyzk/StRym` to create a folder named StRym in your current directory.
1. Enter the StRym folder with `cd StRym`.
1. Run `bash setup_env.sh` to install the required R packages.
1. Run `bash setup_modules.sh` to install the required analysis tools.
1. Install Cytoscape (3.10.4 or later) from [https://cytoscape.org/] using the suggested link for your operating system and start it once to confirm it opens.

### Docker

WIP
