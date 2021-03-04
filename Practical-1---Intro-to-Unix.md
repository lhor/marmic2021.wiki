## 1.1 - Data download

Course data can be downloaded from the archive `/bioinf/transfer/marmic_NGS2021.tar.gz`. In house, everyone has two home directories where you can store and work on your data. One is `/home/your_username`, the other is `/bioinf/home/your_username`. In the `/home` directory you have 20 GB of fast SSD storage, and in `/bioinf/home` you have 250 GB of slower hard disk storage. For this practical, the data is sufficiently large that we need to be working in the `/bioinf/home` directory.

To get the data for the course, first change to your `/bioinf/home/` directory. Before you download the data make sure you have enough storage in your home directory using the `df` command (~14 GB are needed). Then copy and paste the following `rsync` command. `rsync` efficiently transfers and synchronizes files across computer systems. Make sure you include the dot `.` at the end of the `rsync` command - this specifies the target location as the current directory (i.e. your home directory).
Commands:

```
# don't forget to change your_username to your actual username
$ cd /bioinf/home/your_username
$ df -h /bioinf/home/your_username
$ rsync -rv --bwlimit=10000 /bioinf/transfer/marmic_NGS2021.tar.gz . 
$ tar -zxvf marmic_NGS2021.tar.gz
```
Course lectures can be downloaded from owncloud: https://owncloud.mpi-bremen.de/index.php/s/hHY9LYYLrOwmzeo


## 1.2 - Intro to Unix
### Some computer basics
Before you start working on a new computer it's important that you make yourself familiar with the capacities of the machine. Two important aspects in this regard are the number of CPUs and the amount of RAM available.
### CPU
A central processing unit (CPU) is the electronic circuitry within a computer that carries out the instructions of a computer program by performing the basic arithmetic, logical, control and input/output (I/O) operations specified by the instructions. Some compute tasks can be parallelized among multiple CPUs. Parallel computing is a type of computation in which many calculations or the execution of processes are carried out simultaneously.
Let’s have a look how many CPUs there are on the linux-desktops:

```
$ lscpu
```

And how do you know how many of these CPUs are still free for you to use to run your program?

```
$ top
```

First you will see who is running what on the machine. You can get an idea if someone is running parallel processes (if there are many entries of the same command or if the CPUs of a single line are greater than 100% (100% indicates a single CPU is in use). It's always important to look at this before you start a job. Other people running programs will be affected by what you do, and vice versa. 

Also, look at the load averages to better understand CPU load. These are important. The linux-desktop machines have 40 CPUs/threads each. If all threads are running full speed, we expect load averages of 40. So a fully loaded single CPU = 1; 40 fully loaded CPUs = 40. This is like a crowded highway, but traffic is at least moving. If load average exceeds the full capacity (i.e. on the linux desktop the load average is greater than 40) there is a traffic jam and everyone's jobs slow down. These types of conflicts are resolved by the operating system (OS). Traffic slows down but the machine will not crash.

### RAM 

Random-access memory (RAM) is a form of computer data storage which stores frequently used program instructions to increase the general speed of a system. A RAM device allows data items to be read or written in almost the same amount of time irrespective of the physical location of data inside the memory. In contrast, on other direct-access data storage media such as hard disks, CD-RWs, DVD-RWs, the time required to read and write data varies significantly depending on their physical locations on the recording medium, due to mechanical limitations such as media rotation speeds and arm movement.
First check to see how much memory there is on your linux-desktop:
```
$ cat /proc/meminfo 
```

And to check how much memory is currently available:

```
$ free -g
```
```
       Total	used	free	shared    buff/cache	available
Mem:    125      18      23        0          84           105
Swap:    0        0      0
```

The most important number for you is the “available” memory. Make sure to only start a process if there is enough memory available. In case you are not familiar with your program observe the memory on the machine while running the program and cancel it in case it uses too much memory.  If there is too much memory used by all running processes the computer stores and retrieves data from secondary storage (disk) for use in main memory (RAM). If this is happening it will be indicated by increasing swap numbers. This will slow down your computer and might eventually crash it.

### Connecting to other servers
If the computer you're logged into is very busy, it's probably a good idea to find one that's not being used as heavily. We can connect to other computers using the secure shell protocol. For example:

    $ ssh linux-desktop-1

At the MPI we have a number of other servers meant for higher performance computing. These include the bigmem servers (1-4), and the HPC cluster. We won't use these in this course, but be aware of them should you have more compute intensive needs at a later date. 

For now, we're going to distribute you across the six linux-desktops so that we don't overload any one of them.

## 1.3 Getting things installed
There's a lot of software we'll be using this week that isn't available on the servers already. 
In general, we've found the easiest way to install software that's not already available is to use the conda package manager. This is because you can't install software directly on the servers by yourself, and so with conda, you can install your own local versions of software. Another useful feature of conda is that you can create separate environments, which helps to avoid compatibility and dependency problems. We'll make use of these later in the week.

To install conda, first change to your `/home/` directory:

    $ cd ~

Then download the Miniconda installer script:

    $ wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh

Then run the installer:

    $ bash Miniconda3-latest-Linux-x86_64.sh

You will be asked a couple of questions, and you should say yes to them.
By default conda activates the (base) environment. Right now we'll stick to that.
Next, restart your terminal to activate conda, and run

    $ conda config --set auto_activate_base false

## 1.4 The official conda environment for this year

For the first time we are going to use a conda environment specially designed for this class. This environment is just a compilation of the programs not available at the MPI servers but that are useful for the activities of this week (and it will make our life easier :) <br>

To setup the environment please do:
```
conda env create -f marmic2021.yml
```
and voilà! If everything went well you are golden, happy computing!
