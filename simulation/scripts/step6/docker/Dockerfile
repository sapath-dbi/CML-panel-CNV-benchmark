# Step 6 (D44): Bamgineer in its own image. Base = the authors' image suluxan/bamgineer-v2
# (sha256:e7df860d..., built 2020-02-12; Ubuntu 18.04, Python 2.7.17, pysam 0.8.4, pandas 0.24.2, samtools 1.2,
# bedtools 2.26.0, sambamba 0.5.4, Java 8, Beagle 09Nov15; code at commit e27a1a4).
# The code is replaced with the repository HEAD 5cb12db (2020-07-30), whose only change in src/ is
# "--overflow-list-size 600000" for sambamba markdup (utils.py). Nothing else is installed.
FROM suluxan/bamgineer-v2@sha256:e7df860d53ead630e52cae3bd897e1dd2aafe43ade4fca4e2d9484437e8d977f
COPY src /bamgineer/src
ENTRYPOINT ["python", "/bamgineer/src/simulate.py"]
