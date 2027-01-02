インストール方法
================

CMake、C99 と Fortran のコンパイラ、BLAS、LAPACK を用意してください。
MPI は必要に応じて導入します。
`GitHub Releases <https://github.com/issp-center-dev/HPhi/releases>`_
から、StdFace と PDF マニュアルを同梱した HPhi の配布ファイルを取得します。
GitHub が自動生成するソースアーカイブには StdFace が含まれません。

.. parsed-literal::

   tar xzf HPhi-|release|.tar.gz
   cd HPhi-|release|
   mkdir build && cd build
   cmake .. -DCMAKE_BUILD_TYPE=Release
   cmake --build . --parallel 4
   ./src/HPhi -v

MPI を無効にする場合は CMake の設定時に ``-DENABLE_MPI=OFF`` を指定します。
コンパイラを変える場合は、別のビルドディレクトリを使ってください。

全対角化の計算に\ ``ScaLAPACK``\ を使用する場合には、\ ``-DUSE_SCALAPACK=ON``\
のオプションをcmake時につけてください。
全対角化の計算に\ ``ELPA``\ を使用する場合には、\ ``-DUSE_ELPA=ON``\
のオプションをcmake時につけてください（ScaLAPACKとMPIが必要です。
``USE_SCALAPACK`` は自動的に有効化されます）。ELPAが標準外のパスに
インストールされている場合は\ ``-DELPA_ROOT=/path/to/elpa``\ で場所を
指定してください（``ELPA_INCLUDE_DIR``/``ELPA_LIBRARY`` での個別指定も
可能です）。

.. note::

   ELPAビルド時のプラットフォーム注意（AMD EPYC + Mellanox InfiniBand
   クラスタ、Intel oneAPI 2022 / Intel MPI 2021.7 で実機確認済み。
   いずれも物性研スパコン kugui で実際に遭遇・診断した事例です）:

   * **AVX-512 を持たない CPU**\ （AMD EPYC Rome/Milan など）では、ELPA
     本体の configure に ``--disable-avx512 --disable-avx512-kernels``
     を付けてください。ELPA はビルドホストの能力に関係なく AVX-512
     カーネルをコンパイルし、ランタイムのカーネル選択がそれを選ぶ
     ことがあります。その場合、2段ソルバ経路
     （\ ``single_hh_trafo_*_AVX512_*``\ ）で不正命令（SIGILL）により
     クラッシュします。小さい行列（1段ソルバ経路）では発症しない
     ため、見落としやすい点に注意してください。
   * **Intel MPI** を Mellanox（mlx/UCX プロバイダ）環境で使う場合、
     ``ExpecMode`` 1 または 2 の複数ランク実行が物理量収集
     （\ ``MPI_Gatherv``\ ）で既定チューニングのアルゴリズムにより
     デッドロックすることがあります。回避策として
     ``I_MPI_ADJUST_GATHERV=3``\ （マルチノード可）または
     ``I_MPI_FABRICS=shm``\ （単一ノードのみ）を設定してください。

``config/`` にある設定ファイルを使ってコンパイラを選ぶこともできます。
GCC では ``cmake .. -DCONFIG=gcc``、Intel コンパイラでは
``cmake .. -DCONFIG=intel`` とします。

.. tip::

   Git で取得した場合は、リポジトリのルートで
   ``git submodule update --init --recursive`` を実行すると、対応する版の
   StdFace を取得できます。CMake も Git の作業ツリーでは既定でこのコマンドを
   実行します。別に用意した StdFace を使う場合は、CMake の設定時に
   ``-DSTDFACE_DIR=/path/to/StdFace`` を指定してください。

BLAS/LAPACK の数値結果の自己検査
--------------------------------

HPhi は計算開始時に一度、全 MPI ランクで、リンクされた CPU 版 LAPACK の
``ZHEEV`` と ``ZHEEVD`` を検査します。小規模な複素エルミート行列について
既知の固有値、残差、固有ベクトルの直交性を独立したスカラー演算で照合します。
LAPACK が ``INFO=0`` を返していても、一つでも異常なランクがあれば
計算出力の生成前に非ゼロ終了し、ランク・ルーチン・異常項目を表示します。
バージョン表示と標準モードのドライランでは検査しません。

一部の aarch64 CPU で OpenBLAS 0.3.26/0.3.27 の ``armv8sve`` カーネルが
複素内積を誤り、LOBCG の発散や複素全対角化の誤答が生じることが報告されています。
`HPhi #455 <https://github.com/issp-center-dev/HPhi/issues/455>`_ と
`Komega #54 <https://github.com/issp-center-dev/Komega/issues/54>`_ を参照してください。
報告された複素内積の不具合が修正された OpenBLAS 0.3.28 以降を使用するか、
対応する ARM 版 OpenBLAS では起動前に以下を設定してください。

.. code-block:: bash

   export OPENBLAS_CORETYPE=ARMV8
   ctest -R '^unittest_blas_check' --output-on-failure

実際の計算ノードで、本番と同じ実行ファイル、ライブラリ、MPI 起動方法、
スレッド設定を用いて試験してください。ビルドノードの成功だけでは、
異なる CPU の正しさを保証できません。自己検査はカーネルを自動変更せず、
全行列サイズ、全 BLAS 演算、ScaLAPACK/ELPA の分散ソルバー、
MAGMA/GPU カーネルを保証するものではありません。
使用するバックエンドの回帰テストを別途実施してください。
