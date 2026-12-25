MPI並列化
=========

本節では :math:`{\mathcal H}\Phi` で使用されるMPI並列化戦略について説明します。

概要
----

:math:`{\mathcal H}\Phi` はMPIを使用して複数プロセス間で計算を並列化します。
ヒルベルト空間の基底状態はMPIプロセス間に分散され、
ハミルトニアンの行列ベクトル積 :math:`\hat{H}|\psi\rangle` が並列に実行されます。

サイトの分類
------------

:math:`N` サイト系で :math:`N_{\rm proc}` MPIプロセスを使用する場合、
サイトは2つのカテゴリに分類されます：

**ローカルサイト** (:math:`N_{\rm local}` サイト)
  量子状態が各プロセス内に格納されるサイト。
  これらのサイトに対する基底状態操作はローカルで実行可能。

**プロセス間サイト** (:math:`N_{\rm inter}` サイト)
  量子状態が複数プロセスにまたがるサイト。
  これらのサイトに対する操作にはMPI通信が必要。

関係式：

.. math::
   N_{\rm local} = N - \log_2(N_{\rm proc})

.. math::
   N_{\rm inter} = \log_2(N_{\rm proc})

例えば、8サイト系で4 MPIプロセス（:math:`N_{\rm proc}=4`）を使用する場合、
ローカルサイト :math:`N_{\rm local}=6`、プロセス間サイト :math:`N_{\rm inter}=2` となります。

MPI通信パターン
---------------

ハミルトニアン中の演算は、必要なMPI通信によって分類されます：

**ローカル演算**
  演算に関わる両サイトがローカルサイト。
  MPI通信は不要。

**MPIsingle演算**
  一方がローカルサイト、他方がプロセス間サイト。
  1つのパートナープロセスとのMPI通信が必要。
  通信相手（origin）は以下で決定：

  .. math::
     \text{origin} = \text{myrank} \oplus T_{\rm pow}[\text{site}]

  ここで :math:`\oplus` はXOR演算、:math:`T_{\rm pow}` は各サイトの2のべき乗です。

**MPIdouble演算**
  両サイトがプロセス間サイト。
  MPI通信が必要だが、受信データは一様に処理可能。
  通信相手は：

  .. math::
     \text{origin} = \text{myrank} \oplus (T_{\rm pow}[\text{site}_1] + T_{\rm pow}[\text{site}_2])

最近接スピン交換のサイト番号の選び方
------------------------------------

スピン1/2系を :math:`2^k` ランクで計算すると、番号が大きい方から :math:`k` 個の
サイトのスピンはランク番号で決まります。このうち2サイトを結ぶハイゼンベルク交換の
非対角項は、両端のスピンが逆向きのランクでだけ作用します。互いに交換結合を持たない
サイトをこの :math:`k` 個に選ぶと、ランク間の負荷の偏りを減らせます。

周期境界の :math:`4\times8` 正方格子で、最近接交換のみ、 :math:`2S^z=0` の場合を
考えます。64ランクではサイト26〜31がプロセス間サイトです。スタンダードモードの
番号では、64本の結合のうち7本がこれらのサイト同士を結びます。元のサイト
0、2、9、11、16、18をこの順で26〜31に割り当て、残りのサイトには元の順のまま
0〜25を割り当てます。これでプロセス間サイト同士の結合は0本になり、片端だけが
プロセス間サイトの結合は10本から24本になります。

:download:`stan.in <../../../../samples/mpi_site_numbering/stan.in>` と
:download:`renumber_sites.py <../../../../samples/mpi_site_numbering/renumber_sites.py>`
を同じディレクトリに保存します。この例では全 :math:`S^z` を固定したスピン1/2模型を
使います。スタンダードモードで定義ファイルを生成し、
番号を変換したディレクトリでエキスパートモードの計算を新しく始めます。

.. code-block:: console

   $ mkdir standard
   $ (cd standard && HPhi -sdry ../stan.in)
   $ python3 renumber_sites.py standard reordered --high-sites 0 2 9 11 16 18
   $ (cd reordered && mpiexec -np 64 HPhi -e namelist.def)

スクリプトは局在スピン、相互作用、励起演算子、観測量の各定義に同じ置換を適用します。
たとえば元のサイト0と1はそれぞれ26と0に移ります。スピン添字と交換係数は元の値を使います。

* ``exchange.def`` の ``0 1 0.5`` は ``26 0 0.5`` になります。
* ``greentwo.def`` の ``0 0 0 1 1 1 1 0`` は ``26 0 26 1 0 1 0 0`` になります。

``reordered/site-map.dat`` の第1列は元の番号、第2列は新しい番号です。
相関関数を元の計算と比較したり元の格子に描いたりするときは、出力のサイト番号を
第2列で引き、第1列の番号に戻します。二体相関出力のサイト番号は第1、3、5、7列です。
固有ベクトル、TPQ状態、リスタートファイルも基底の順序に依存するため、
読み込み先の計算と同じサイト番号で生成してください。

小さい系で確かめるには ``L = 4`` とし、8ランクでサイト0、2、8を末尾に移します。
標準の番号と変換後の番号でCG法の基底エネルギーと、元のサイト番号に戻した相関関数を
比較できます。性能を調べるときは、使用するランク数で ``output/CalcTimer.dat`` の
``All mltply`` を比較します。4×8格子のTPQ法20ステップでは、8ノード、各ノード
8ランク、各ランク16スレッドの条件で40.3秒から28.9秒に短縮されたと報告されています。
`issue #360の測定結果 <https://github.com/issp-center-dev/HPhi/issues/360>`_ を参照してください。

バッチ処理MPI通信
-----------------

MPI通信オーバーヘッドを削減するため、:math:`{\mathcal H}\Phi` は
同じ通信相手（origin）を持つ複数の演算をバッチにグループ化します：

**最適化前：**
  プロセス間サイトを持つ各転送項/相互作用項が個別に ``MPI_Sendrecv`` を呼び出す。
  同じoriginを持つ :math:`N` 項がある場合、:math:`N` 回の独立した通信が発生。

**最適化後：**
  同じoriginを持つ項をグループ化。
  1回の ``MPI_Sendrecv`` で必要なデータを取得し、
  その後 :math:`N` 項すべてをローカルで処理。

この最適化は以下の場合に特に効果的：

* 多くのホッピング項が同じ通信相手を共有する2D/3D格子モデル
* 隣接サイト間に多くの転送項を持つ系

バッチ通信は以下のモデルに実装済み：

* SpinlessFermionモデル（MPIsingle）
* Hubbardモデル（MPIsingle、MPIdouble；InterAllはHubbardGCのみ）
* Spinモデル（Exchange MPIsingle；SpinGCはPairLiftも一括処理）

MPIビルドでは、バッチ通信はデフォルトで有効です。入力ファイルでの指定は不要です。
この最適化は、対応しているプロセス間項の通信・適用経路を変更しますが、
従来の項ごとのMPI通信経路と同じ数値結果を再現するよう設計されています。

.. note::

   **時間発展（TimeEvolution）モードでのバッチ通信の制限**

   ``TETwoBody`` または ``TEOneBody``（expert mode の step 依存型、
   ``NTEInterAllMax > 0`` もしくは ``NTETransferMax > 0``）を使用する
   時間発展計算では、MPI バッチ通信は自動的に無効化され、
   従来の per-term MPI 通信にフォールバックします。

   これは、バッチ通信のグループ構造がプロセス起動時に 1 回だけ初期化される
   設計のため、step ごとに追加・変更される相互作用項を追従できないためです。

   Peierls 代用（AC Laser モード、``PumpType = "AC Laser"``）は
   既存の転送項の係数のみを変更するため、バッチ通信の恩恵を受けられます。

バッチ通信の無効化
~~~~~~~~~~~~~~~~~~

環境変数 ``HPHI_MPI_NOBATCH=1`` を設定すると、MPI通信のバッチ処理を全体で無効化し、
バッチ化前の項ごとのMPI通信にフォールバックします。デバッグや、バッチ最適化が
非バッチ時と同一の結果を再現することの検証に使用します。また、特定の計算機・入力で
従来経路との性能比較を行う場合にも使用できます::

   export HPHI_MPI_NOBATCH=1
   mpirun -np 4 ./HPhi -e namelist.def

起動時に ``MPI batching : ON`` または ``MPI batching : OFF`` と表示されます。
この値は rank 0 で読み込まれ全ランクにブロードキャストされるため、
常に全プロセスで一致します。

分散対称性経路の一時メモリーポリシー
--------------------------------------

分散対称性基底の経路では、基底のdistribution、代表状態directoryのbatch、
行列ベクトル積plan構築について、rankごとの一時メモリーpeakを見積もります。
既定では1 GiB/rankを超える見積もりに対してwarningを表示しますが、
計算は停止しません。

以下の環境変数には、byte単位の符号なし10進整数を指定します。

* ``HPHI_SYMMETRY_MEMORY_WARN_BYTES`` はwarning thresholdを設定します。
  既定値は ``1073741824`` (1 GiB) で、``0`` はwarningを無効にします。
* ``HPHI_SYMMETRY_MEMORY_LIMIT_BYTES`` は任意のhard limitを設定します。
  既定値は ``0`` （無制限）です。0以外を指定すると、追跡対象の一時メモリー
  peakが上限を超える前に、全rankで計算を失敗させます。

例えば、既定のwarning thresholdを維持したまま4 GiB/rankのhard limitを
設定するには、次のように実行します::

   export HPHI_SYMMETRY_MEMORY_LIMIT_BYTES=4294967296
   mpirun -np 4 ./HPhi -e namelist.def

両方の値はrank 0で読み込まれ、全rankへブロードキャストされます。
distribution、directory、行列ベクトル積planの各phaseへ一貫して適用されます。
これらの設定にかかわらず、メモリー確保失敗、整数overflow検査、MPI失敗は
引き続きfatal errorです。

分散sample sortでは、初期値としてnonempty MPI rankごとに64個のregular
sampleを選びます。global sample数131,072はhard limitではなくwarning
thresholdです。nonempty rankが2,048を超えるとrank当たりsample数を減らし、
131,072を超えると1 sample/rankで続行してrank 0からwarningを出します。
実allocationとruntime memory policyの検査は引き続き適用されます。

SpinlessFermionのoff-diagonal two-body Green関数
--------------------------------------------------------

SpinlessFermionにおける
:math:`\langle c^\dagger_i c_j c^\dagger_k c_l \rangle`
のMPI経路は、グランドカノニカル（GC）に加えてカノニカルでも
プロセス間サイトを含む場合に対応しています。

この経路では、グローバルビット表現で演算子列を適用し、
ランク間通信を伴う場合でもフェルミオン符号を一貫して評価します。

MPI前提テストの挙動（ctest）
----------------------------

以下のテストはMPI実行環境を前提とします：

* ``mpi_consistency_*`` （目安: ``-np >= 2``）
* ``lanczos_*_mpidouble`` （目安: ``-np = 16``）

``MPIRUN`` が未設定、または必要なMPIランク条件を満たさない場合、
これらは ``ctest`` 上で ``Skipped`` として報告されます。

スピン1模型のテスト（``*spinone*`` および
``mpi_consistency_threebody_generalspin``）はMPIランク数が3のべき乗である
必要があるため、下記の例のように別途選択して実行します。ランク条件は次のとおりです。

* ``lobcg_spinone_chain_threebody``: ``MPIRUN`` 未設定ではシリアルで実行。
  ``MPIRUN`` 指定時は 3^k ランクのときだけ実行し、それ以外は ``Skipped``。
* ``mpi_consistency_threebody_generalspin`` と ``mpi_*_spinone``: MPI専用、
  ちょうど3ランク。``mpi_*_spinone_np9``: MPI専用、ちょうど9ランク。
  それ以外のランク数や ``MPIRUN`` 未設定では ``Skipped`` になるため、
  3ランク実行と9ランク実行のそれぞれで一部が ``Skipped`` になるのは正常です。
* 残りの ``*spinone*`` テスト（Lanczos、FullDiag、validation）は
  ``MPIRUN`` に関係なくシリアルで実行されます。

例：

.. code-block:: bash

   MPIRUN='mpirun -np 4 --oversubscribe' ctest -L consistency
   MPIRUN='mpirun -np 16 --oversubscribe' ctest -L batching
   MPIRUN='mpirun -np 3 --oversubscribe' ctest -R "spinone|threebody_generalspin"

シリアル実行用のランチャー（``MPIRUNFC``）
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

テストスクリプトは、``-sdry`` による入力ファイル生成やシリアルの参照計算のために、
HPhiをシリアルでも実行します。このような呼び出しには ``${MPIRUNFC}``
（既定では空）が前置されています。ランチャーなしではMPIバイナリを起動できない
環境（Slurmの ``srun`` など）では、両方の変数を指定してください：

.. code-block:: bash

   make test "MPIRUN=srun -n 4" "MPIRUNFC=srun -n 1"

テストを追加する際は、シリアル実行のHPhi呼び出しには ``${MPIRUNFC}`` を、
並列実行には ``${MPIRUN}`` を前置してください。

フェルミオン符号
----------------

フェルミオン系（Hubbard、SpinlessFermion）では、
演算子の反交換から生じるフェルミオン符号をMPI通信時に注意深く扱う必要があります。

符号は ``SgnBit`` 関数を使用して計算され、
生成演算子と消滅演算子の間の占有状態数をカウントします。
この符号は初期化時に事前計算され、各転送グループと共に格納されます。

プロセス数の要件
----------------

MPIプロセス数は特定の制約を満たす必要があります：

**Hubbard/近藤モデル**
  プロセス数 = :math:`4^n` （1サイトあたり4状態: 空、上、下、二重占有）

**スピン1/2モデル**
  プロセス数 = :math:`2^n` （1サイトあたり2状態: 上、下）

**一般スピンモデル**
  プロセス数 = プロセス間サイトの :math:`(2S_i+1)` の積

プロセス数設定の詳細は :ref:`Subsec:process` を参照してください。
