.. highlight:: none

.. _Ch:Prerequisite:

要件
====

:math:`{\mathcal H}\Phi` のコンパイルおよび使用には次のものが必要です。

 * C/fortran コンパイラ (インテル、富士通、GNUなど)
 * BLAS/LAPACKライブラリ (インテルMKL, 富士通, ATLASなど)
 * MPIライブラリ (MPI並列を行わない場合は必要ありません)
 * ScaLAPACKライブラリ (全対角化で使用しない場合は必要ありません)
 * MAGMAライブラリ (全対角化で使用しない場合は必要ありません)
 * ELPAライブラリ (全対角化で使用しない場合は必要ありません。非スレッド版が必要で、CPU実行には 2021.11 以降、GPU実行には CUDA を有効にしてビルドした 2023.11.001 以降が必要です)

.. tip::

 | **例/ intelコンパイラーでの設定**
 | intelコンパイラを使用する場合には、コンパイラに付属の設定用スクリプトを使用するのが簡単です。
 | 64ビットOSでbashを使っている場合には
 
 | ``source /opt/intel/bin/compilervars.sh intel64``
 | または
 | ``source /opt/intel/bin/iccvars.sh intel64``
 | ``source /opt/intel/mkl/bin/mklvars.sh``
 
等を\ ``~/.bashrc``\ に記載してください。
詳しくはお手持ちのコンパイラ、ライブラリのマニュアルをお読みください。

MPI 回帰試験
------------

対称性と再開の試験には Python 3.10 以降と NumPy を使用します。
シェル試験には ``awk`` などの POSIX ユーティリティを使用します。
SpinGC と Kondo の時間発展試験を一緒に実行するには、MPI と C の OpenMP を
有効にしてビルドし、ソースディレクトリで次を実行します。

.. code-block:: sh

   MPIRUN="mpiexec -np 4" OMP_NUM_THREADS=2 ctest --test-dir build \
     --output-on-failure -R '^symmetry_(spingc|kondo)_te$'

この試験入力が対応するランク数は SpinGC が 1・4・16、Kondo が 1・2・4・16
です。それ以外の正のランク数は CTest でスキップされます。
SpinGC の試験は、マルチスレッド時に HPhi が報告するスレッド数も確認します。

FullDiag の ``HPHI_FD_REQUIRE_BACKENDS=LAPACK,ScaLAPACK,ELPA`` は、
指定したすべてのバックエンドで数値比較が成功することを要求します。
対応するライブラリを有効にしてビルドし、分散バックエンドには2ランク以上を
使用してください。``HPHI_FD_CASES=boundary`` はセクター FullDiag 試験で
小さい対称性セクターを選びます。この Spin セクターの次元は10です。
通常基底のスピンレス試験では次元32のグランドカノニカル基底も検査します。
