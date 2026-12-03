# convex_and_concave_sums
## Description
This repository presents the code in SageMath and Python developped to explore the number of triangulations of convex and concave sums of chirotopes. The examples and experimental results are given with chirotopes of size 10, but the experiments can be run with smaller sizes of chirotopes too.

## Organisation
- ```chirotope_db/```
	 contains some files from the db of chirotopes of Aichholzer's webpage http://www.ist.tugraz.at/aichholzer/research/rp/triangulations/ordertypes/ (we copy the relevant files for our experiment as the webpage is not working at the moment)
- ```compute_polynomial_db/```
	 contains the code to precompute the weak triangulation polynomials
- ```draw/```
	contains a code to draw a chirotope from its points coordinates in Aichholzer's database
- ```launch_experiments/```
	contains the code to launch the experiments, as well as dumps of the (rounded) values we have obtained through these experiments (we only provide rounded dumps to save the space on this repository, but the code to launch the experiments computes exact values)
	- ```asymptotics.py``` contains the code to run Experiment 1 (see below)
	- ```exact_convex_sum.py``` contains the code to run Experiment 2 (see below)
	- ```koch_experiment.py``` contains the code to run Experiment 3 (see below)
	- ```exact_to_approx_converter.py``` is used to convert the large exact dumps into a smaller dump of rounded values, to save space
- ```lib/```
	contains most functions related to the experiments
	- ```best_records.py``` contains a simple module to store a dictionary of heaps ; we use it to record the best values for different statistics when reading the dumps of the experiments. This helps making the code more readable to delay this part in a devoted module.
	- ```dump_stats.py``` is a module to save the dumps of the experiments in a compressed pickle files, as well as recording some of the already seen values to save some computation time. There again, it is mostly used to separate this part from the rest of the code to make it more readable.
	- ```parsechirotopedb.py``` is used to read the binary file from the database of chirotopes of Aichholzer and co-authors.
	- ```polynomial_database_functions.py``` converts a polynomial saved in a numpy file to a SageMath polynomial.
	- ```triangulation_polynomials_functions.py``` contains the mathematical functions to work with weak triangulations polynomials, and in particular to compute the weak triangulation polynomial of a convex sum
	- ```weak_triangulations_functions.py``` implements an adaptation of Alvarez and Seidel's Algorithm to compute the weak triangulation polynomial of a chirotope
- ```./read_dumps.py```
  is a python code used to read the dumps of the different experiments
- ```README.md```
- ```standalone/.standalone_one_chirotope.py ```
  is a sagemath code to run all the experiments for one given rooted chirotope. It only relies on the chirotope db, not the precomputations nor any dump, so it can almost be run directly, after rebuilding the large file of chirotopes of size 10 (see quick start).

## Quick start

### Cloning the repository and rebuilding the database of chirotopes of size 10

Unfortunately, anonymous github is not compatible with files bigger than 8MB, and does not handle git lfs (for handling large files in repository); and github forbids files larger than 100MB for each file, so we had to make do. 

First clone (or download) the repository: (the repository size is about 5GB)

	git clone https://github.com/authorssubmission77SOCG27/convex_and_concave_sums.git

Then please rebuild the large file of chirotopes of size 10 of Aichholzer's database: 

	cd chirotope_db;
	cat otypes10.b16_part_* > otypes10.b16 ;


### Launching a standalone experiment
From folder ```standalone/```:

	./standalone_one_chirotope.py 10 2374662 1

will run from scratch the experiments on the rooted chirotope ```(2374662,1)``` in the database of chirotopes of size ```10```; and the following command will run the experiments on the rooted chirotope ```(657216, 1)```:

	./standalone_one_chirotope.py 10 657216 1


## Reading the result dumps for the whole database of rooted chirotopes of size 10

### About Pickle
The dumps of our experiments have been saved using ```pickle``` and ```gzip```. As ```pickle``` executes Python when unpickling files, the documentation warns about the fact that only data from a trusted source should be unpickled. To ensure the user about the safety of our code, we have implemented the following: 
1) We provide in ```standalone/``` a way to run the experiments on a given chirotope from scratch, without relying on any dump and pickled file. This makes it possible to check by hand the values we obtained for a specific chirotope.
2) To read the values obtained on the whole chirotope database without recomputing them, it is necessary to use ```pickle``` to read the dumps.  We have followed the recommendation from the official doc (https://docs.python.org/3/library/pickle.html#restricting-globals) and restricted the usage of ```pickle``` to only four safe Python types (```int,list,dict,decimal```).

### Instructions to read the rounded values saved in this repository

To read the dumps and show the 10 smallest values of W(4) and the 10 largest values obtained for W(4,2):

	./read_dumps.py 10 --approx -e asymptotics

To read the dumps and show the 10 (rounded) smallest triangulation numbers obtained with some iterations of convex sums of chirotopes:

	./read_dumps.py 10 --approx -e exact_convex_sums

To read the dumps and show the 10 (rounded) largest triangulation numbers obtained from Koch chains constructions

	./read_dumps.py 10 --approx -e koch_experiments

Due to the size of the files, and the decompression cost, it can take a few minutes to read the dumps. 

The program prints the 10 smallest/largest values obtained, as well as the complete list of rooted chirotopes realising them. To change the number of followed records, we can add option ```-r```. For instance:

	./read_dumps.py 10 --approx -e asymptotics -r 20

 will read the dumps and show the 20 smallest values of W(4).

If *exact* values are needed, please launch the experiments first to create the complete dumps (see Section launching experiments), then remove option ```--approx``` to read from the dumps of the exact values.


## Launching the experiments
### First step: precomputing the database of weak triangulation polynomials
```./chirotope_to_polynomial.py``` takes two arguments, the size of chirotopes to be considered, and the index of the starting chirotope to be considered. It will then compute and save in a file the weak triangulation polynomials associated to the next x chirotopes, starting from the index given in argument, where x depends on the size of the database, typically x=100 000 for size 10 chirotopes, and x=1000 for size 9 chirotopes.

We compute these polynomials and save them in several numpy compressed files. The following command launches the full computation using 7 threads. From ```compute_polynomial_db/```:
 
	seq -f'%.0f' 0 100000 14300000 | xargs -P 7 -n 1 ./chirotope_to_polynomial_db.py 10  > /dev/null &

This should take several hours, less than a day, depending on the number of cores. The final folder should be around 3.6GB.

Note that this procedure computes and saves a small variant of the weak triangulation polynomials, that counts edge degrees instead of triangulation degrees. This means that the computed polynomials have an extra ```uv``` in factor. We remove this factor automatically during the conversion to a SageMath polynomial in  ```polynomial_database_functions.py```, and this is done manually in ```standalone_chirotope.py```. 


### Experiment 1: Asymptotics estimations
From ```launch_experiments/```, to compute the exact values of W(4) and W(4,2) for every rooted chirotope of size 10:

	for i in {0..14}; do ./asymptotics.py 10 $(($i*10)) $((($i+1)*10))& done;

These values are linked to the exponential growth of iterated convex sums. This should take a few hours. The size of the dumps should be less than 400Mo. In fact the rounded dumps we have provided in the ```approx``` folder are exact.

### Experiment 2: Exact convex sums

From ```launch_experiments/```, to compute the exact number of triangulations of the first 32 iterated convex sums for every rooted chirotope of size 10, using 7 threads:

	seq 0 143 | xargs -P 7 -n 1 ./exact_convex_sum.py 10 &

This should take a long night on a modern computer. The size of the final dumps should be around 65GB.


### Experiment 3: Koch chains constructions
From ```launch_experiments/```, to compute the exact number of triangulations of the first 5-level Koch chains for every rooted chirotope of size 10, as well as the value of W_{K2}(4,2), using 7 threads:

	seq 0 143 | xargs -P 7 -n 1 ./koch_experiment.py 10


This should take a lot of time (several days / weeks) depending on the computer, and the number of available cores. The size of the final dumps should be around 11GB.

### Rounding values to save some space
The conversion from exact dumps to rounded ones that was used to provide the rounded values on this repository is done using ```exact_to_approx_converter.py```


## Drawing a rooted chirotope
From ```draw/```:

	./draw_chirotope 10 2374662 --radial --unavoidable --root 1

will save an image of the chirotope number ```2374662``` in the database of chirotopes of size ```10```. The root ```1``` will be colored in red. The unavavoidable edges are drawn with a light stroke, and the unavoidable edges following the radial order around the root are drawn with a thick stroke.
