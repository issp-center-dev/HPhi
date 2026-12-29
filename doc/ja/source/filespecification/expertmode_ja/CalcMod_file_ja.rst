.. highlight:: none

.. _Subsec:calcmod:

CalcModファイル
~~~~~~~~~~~~~~~

| 計算手法、計算モデル、出力モードを指定します。以下のようなフォーマットをしています。

::

    CalcType     0
    CalcModel    2
    CalcEigenVec 0

| 

ファイル形式
^^^^^^^^^^^^

[string01] [int01]

パラメータ
^^^^^^^^^^

-  :math:`[`\ string01\ :math:`]`

   **形式 :** string型 (固定)

   **説明 :** キーワードを指定します。

-  :math:`[`\ int01\ :math:`]`

   **形式 :** int型

   | **説明 :** キーワードにひも付けられるパラメータを指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  キーワードを記載後、半角空白を開けた後に整数値を書きます。

-  各キーワードは順不同に記述できます。

-  指定したキーワード、ファイルが存在しない場合はエラー終了します。

-  キーワードCalcType, CalcModelは省略できません。
   省略した場合はエラー終了します。

-  :math:`\#`\ で始まる行は読み飛ばされます。

 

キーワード
^^^^^^^^^^

次に各キーワードで指定されるパラメータに関して説明します。

-  ``CalcType``

   **形式 :** int型

   | **説明 :** 計算手法の指定を行います。
   | 0: Lanczos法
   | 1: mTPQ計算
   | 2: 全対角化
   | 3: LOBCG法
   | 4: 実時間発展
   | 5: cTPQ計算
   | を選択することができます。

-  ``CalcModel``

   **形式 :** int型

   | **説明 :** 計算モデルの指定を行います。
   | 0: fermion
     Hubbard模型(カノニカル：粒子数・\ :math:`S_z`\ 保存、粒子数・\ :math:`S_z`\ 非保存)
   | 1: スピン模型(カノニカル：\ :math:`S_z`\ 保存)
   | 2: 近藤模型(カノニカル：粒子数・\ :math:`S_z`\ 保存)
   | 3: fermion
     Hubbard模型(グランドカノニカル：粒子数・\ :math:`S_z`\ 非保存)
   | 4: スピン模型(グランドカノニカル：\ :math:`S_z`\ 非保存)
   | 5: 近藤模型(グランドカノニカル：粒子数・\ :math:`S_z`\ 非保存)
   | 7: スピンレスフェルミオン模型(カノニカル：粒子数保存)
   | 8: スピンレスフェルミオン模型(グランドカノニカル：粒子数非保存)
   | 9: :math:`t`-:math:`J`\ 模型(カノニカル：粒子数保存、または粒子数・\ :math:`S_z`\ 保存)
   | 10: :math:`t`-:math:`J`\ 模型(グランドカノニカル)
   | を選択することが出来ます。 fermion
     Hubbard模型で粒子数保存・\ :math:`S_z`\ 非保存を選択する場合は、粒子数のみを指定することで計算が可能となります。
   | :math:`t`-:math:`J`\ 模型(9, 10)は fermion
     Hubbard模型と同じく ``NCond`` / ``2Sz`` で保存量を選択します(カノニカル(9)で ``NCond`` のみを指定すると全電子数保存、``NCond`` と ``2Sz`` の両方を指定すると\ :math:`S_z`\ も保存)。二重占有した状態はヒルベルト空間から除外されます(各サイトの局所次元は空・上・下の3)。これらはエキスパートモードでのみ利用可能です。なお MPI 並列のプロセス数は、局所次元が3であっても fermion Hubbard模型と同じく4のべき乗(\ **3のべき乗ではありません**\ )です。これは内部表現が1サイトあたり4状態を保持するためです。
   | スピンレスフェルミオン模型（7、8）では、``Trans`` （ホッピング）、``CoulombInter``
     （サイト間密度相互作用）、:ref:`InterAll <Subsec:interall>` の対角項が使えます。
     ``TransSym`` を使わない場合、非対角な二体項は :ref:`NBodyInterAll <Subsec:nbodyinterall>`
     で ``N=2`` として指定します。``TransSym`` を使う場合は、対称性を満たす非対角項を
     ``InterAll`` で直接指定できます。時間発展では ``NBodyInterAll`` は使用できません。
     CoulombIntra、Hund、Exchange、PairHopにはスピン自由度が必要です。

-  ``CalcEigenVec``

   **形式 :** int型 (デフォルト値 0)

   | **説明 :** 固有ベクトルを計算する際の手法の指定を行います。
   | 0: Lanczos法+CG法
     (Lanczos法での収束が十分でない場合にCG法での固有ベクトル計算が行われます)
   | 1: Lanczos法
   | で選択することが出来ます。

-  ``InitialVecType``

   **形式 :** int型 (デフォルト値 0)

   | **説明 :** 固有ベクトル(:math:`v0`)の初期値の型の指定を行います。
   | -1:実部、虚部ともに正規分布乱数で与えられます。したがって,規格化した初期ベクトルは :math:`N_{\rm H}` 次元の超球面上に一様分布したものとなります。
   | 0: 複素数(:math:`{\rm Re}[v0]\in[-1:1]`, :math:`{\rm Im}[v0]\in[-1:1]` ).
   | 1: 実数(:math:`{\rm Re}[v0]\in[-1:1]`, :math:`{\rm Im}[v0]=0`).
   | から選択することが出来ます。

-  ``OutputEigenVec``

   **形式 :** int型 (デフォルト値 0)

   **説明 :** 固有ベクトルの出力の指定を行います。
   0: 出力なし
   1: 出力あり
   から選択することが出来ます。
   FullDiag計算では、全固有ベクトルが出力されます。MPI実行時も、
   各ファイルには分割されていない1本の固有ベクトルが格納されます。
   ``TransSym`` 指定時のFullDiagは、全sector固有状態を同じファイル名で、
   状態とMPIランクごとのsector checkpointとして保存します
   （:ref:`Subsec:eigenvec` を参照）。

-  ``InputEigenVec``

   **形式 :** int型 (デフォルト値 0)

   **説明 :** 固有ベクトルの入力の指定を行います。
   0: 入力なし
   1: 入力あり
   から選択することが出来ます。

   状態importはsolver継続とは別です。CGは最適化を再開せず入力状態を評価し、
   TimeEvolutionはstep 0から新しい時計を開始します。v3 importはsourceの
   method/state/step/time/scalarを来歴として記録し、basis identityとphaseの一致を
   検査します。copy手順は :ref:`Subsec:restart_v3` を参照してください。

-  ``ReStart``

   **形式 :** int型 (デフォルト値 0)

   **説明 :** 再計算用のモードを指定します。
   0: 再計算なし
   1: リスタートベクトル入力なし、出力あり
   2: リスタートベクトル入力あり、出力あり
   3: リスタートベクトル入力あり、出力なし
   から選択することが出来ます。

   CG、mTPQ、cTPQ、TimeEvolutionはraw基底と ``TransSym`` 基底でv3 manifest形式を
   使います。保存時と現在のMPI process数は異なってもかまいません。sector v3継続では
   metadata layout 0/1の変更も許します。``ReStart=3`` はcheckpointを書き直しません。v3の
   ``Lanczos_max`` は絶対的な最終上限です。小さくした上限でno-opになる場合、復元状態を
   評価しますが、履歴行の追加とcheckpoint更新は行いません。CG収束終端checkpointは現在の
   ``LanczosEps`` で再判定し、厳しい許容誤差では反復を再開できます。上限によるno-opは
   現在の収束を主張しません。manifestが参照するv3 dataの欠損・破損はfatalで、legacyへ
   fallbackしません。詳細は :ref:`Subsec:restart_v3` を参照してください。

   legacy raw CG/TPQとTimeEvolutionは従来の意味で読込可能です。特にlegacy CGは追加反復の
   labelを1から開始し、以前の ``Lanczos_Step`` prefixを復旧しません。基底状態Lanczosと
   ``CalcSpec`` restartは別のlegacy経路です。

-  ``CalcSpec``

   **形式 :** int型 (デフォルト値 0)

   **説明 :** 動的グリーン関数の計算モードを指定します。
   0: 動的グリーン関数の計算なし
   1: 入力ベクトル・励起状態生成ファイルを読み込み計算
   2: 三重対角行列の成分を読み込み再計算
   3: 三重対角行列の成分と再計算用ベクトルを出力
   4: 三重対角行列の成分と再計算用ベクトルを読み込み再計算
   5: 三重対角行列の成分と再計算用ベクトルを読み込み再計算・再出力
   から選択することが出来ます。

   BiCG (``CalcType=3``) のモード4・5では、各反復の残差を射影するため、
   元の ``SpectrumVec`` と励起演算子ファイルから励起状態も再構築します。
   保存時と同じハミルトニアン・演算子・固有ベクトル・MPIプロセス数を使用してください。
   ``Lanczos_max`` は追加反復数の上限です。モード4では係数・ベクトルともに
   保存ファイルを変更しません。続きの状態を保存するにはモード5を使用します。
   係数と全ランクのベクトルがすべて存在しない場合、モード4・5は最初から計算します。
   一部だけが欠けた保存データ、切り詰められたベクトル、保存反復数の不一致は
   全ランクでエラーになります。モード2には係数ファイルが必要ですが、
   固有ベクトル・残差ベクトルのファイルは不要です。

   FullDiag のスペクトル計算では ``CalcSpec=1`` と入力固有ベクトルを指定します。
   2～5 は Krylov 法の再開データを扱うモードです。FullDiag は行列を定義から生成する場合も
   ファイルから読み込む場合も、これらのモードを入力時にエラーとして扱います。
   カーネル多項式法のモード(ModParaで ``KPMNumMoment`` :math:`>0`\ 、
   :ref:`Subsec:modpara_kpm` 参照)では、1はChebyshevモーメントを計算して保存し、
   2は保存したモーメントからスペクトルを再計算します。3～5はエラーになります。

-  ``OutputHam``

   **形式 :** int型 (デフォルト値 0)

   **説明 :** (FullDiag) ハミルトニアンの出力モードを指定します。
   0: 出力なし
   1: 出力あり
   から選択することが出来ます。

-  ``InputHam``

   **形式 :** int型 (デフォルト値 0)

   **説明 :** (FullDiag) ハミルトニアンの入力モードを指定します。
   0: 入力なし
   1: 入力あり
   から選択することが出来ます。

   | 注: ``Solver 3`` (ELPA) を複数MPIプロセスで使用する場合、ハミルトニアンは
     分散形式で生成されるため、``TransSym`` を指定しない通常のFullDiagでは
     ``OutputHam``/``InputHam`` の指定は起動時にエラーとして拒否されます。
     ハミルトニアンの入出力が必要な場合は1プロセスで実行するか、別の
     ``Solver`` を使用してください。
   | ``TransSym`` を指定したFullDiagでは、 ``OutputHam=1`` がsectorの行列を
     識別情報付きのMatrix Market形式 ``##_ham_sector.mtx`` で出力して終了し、
     ``InputHam=1`` がその行列を読み込んで対角化します。この形式はMPIランク数と
     ``Solver`` （ELPAの複数ランクを含む）を変えて読み込めます。
     :ref:`Subsec:ham` を参照してください。他の計算手法では ``TransSym`` と
     併用できません。

-  ``OutputExcitedVec``

   **形式 :** int型 (デフォルト値 0)

   **説明 :** 励起ベクトルの出力の指定を行います。
   0: 出力なし
   1: 出力あり
   から選択することが出来ます。

   
-  ``OutputDataHead``

   **形式 :** int型 (デフォルト値 0)

   | **説明 :** TPQ/TE計算の物理量出力ファイル (``SS``、``Norm``、``Flct``) のファイル名にModParaファイルの ``CDataFileHead`` で指定したヘッダ文字列をプレフィックスとして付与するかどうかを指定します。
   | 0: プレフィックスを付与しない (例: ``SS_rand0.dat``)。
   | 1: ``CDataFileHead`` のプレフィックスを付与する (例: ``zvo_SS_rand0.dat``)。
   | TPQ/cTPQで ``OutputGreenFormat=1`` を指定した場合、集約された物理量出力ファイル名は ``SS_tpq.dat``、``Norm_tpq.dat``、``Flct_tpq.dat`` になります。``OutputDataHead=1`` の場合は同様にこれらの名前へプレフィックスが付与されます。

-  ``OutputGreenFormat``

   **形式 :** int型 (デフォルト値 0)

   | **説明 :** Green関数出力ファイル、およびTPQ/cTPQの物理量出力ファイルの形式を指定します。
   | 0: 従来の分割ファイル形式。
   | 1: TPQ/cTPQ、実時間発展、全対角化、LOBCGで、index列付きの集約ファイル形式。
   | 集約形式では、TPQ/cTPQのGreen関数出力と物理量出力の各行の先頭に ``set`` と ``step``、実時間発展の各行の先頭に ``step``、全対角化/LOBCGの各行の先頭に ``eigen`` が追加されます。
   | TPQ/cTPQの物理量は ``SS_rand*.dat``、``Norm_rand*.dat``、``Flct_rand*.dat`` ではなく、``SS_tpq.dat``、``Norm_tpq.dat``、``Flct_tpq.dat`` に出力されます。
   | LOBCGの ``AnomalousG`` は既存出力が eigen 番号別ではないため、従来形式のまま出力されます。

-  ``Solver``

   **形式 :** int型 (デフォルト値: 旧キーワードから自動決定)

   | **説明 :** (FullDiag)
     全対角化計算の対角化バックエンドを指定します。
   | 0: LAPACK (逐次)
   | 1: ScaLAPACK
   | 2: MAGMA (シングルノード・マルチGPU)
   | 3: ELPA (マルチノード対応、CPU/GPU)
   | FullDiagで未指定の場合は、従来の優先順位に従って
     ``Scalapack``/``NGPU`` キーワードから自動決定されます。
     ``Solver 3`` は ELPA を有効にしたビルド (``USE_ELPA=ON``) が必要です。
   | **使用例 (エキスパートモード):** ``calcmod.def`` に ``Solver``
     (必要に応じて ``ExpecMode`` も) を記載し、

   ::

       CalcType     2
       CalcModel    0
       Solver       3
       ExpecMode    2

   | 任意のMPIプロセス数でエキスパートモードとして実行します:

   ::

       mpiexec -np 4 HPhi -e namelist.def

   スタンダードモードで上の例を使うには、FullDiagの入力に ``Solver = 3`` と
   ``ExpecMode = 2`` を加え、必要なプロセス数で ``HPhi -s stan.in`` を実行します。
   ``HPhi -sdry stan.in`` で生成された ``calcmod.def`` を確認できます。
   旧キーワード ``Scalapack`` を併記した場合も、``Solver`` がバックエンドを指定します。
   対応するバックエンドでGPU数を指定するには ``NGPU`` を使います。並列アルゴリズムと
   バックエンドの速度比較は :ref:`Sec:ParallelFullDiag` を参照してください。

-  ``Scalapack``

   **形式 :** int型 (デフォルト値 0)

   | **説明 :** (FullDiag)
     全対角化計算でのScaLAPACKライブラリの使用有無を指定します。
   | 0: ScaLAPACKを使用しない。
   | 1: ScaLAPACKを使用する。
   | で選択することが出来ます。
   | (非推奨) 本キーワードは後方互換のために残されています。
     今後は ``Solver 1`` を使用してください。
   | 本キーワードは ``CalcType=2`` (FullDiag) 専用です。それ以外の計算タイプ
     では警告を表示して無視し、通常のMPIサイト分割を維持します。一方、
     FullDiag以外で ``Solver`` 1、2、3を明示指定した場合は入力エラーになります。

-  ``NGPU``

   **形式 :** int型 (デフォルト値: 下記参照)

   | **説明 :** (FullDiag)
     ノードあたりの使用 GPU 枚数を指定します。
   | デフォルト値は次のとおりです:
     ``Solver`` を明示指定しない場合は MAGMA 有効ビルドで 2、それ以外は 0
     (従来どおりの挙動)。``Solver`` を明示指定した場合は ``Solver 2``
     (MAGMA) のみ 2、それ以外 (``Solver 0/1/3``) は 0
     (ELPA は既定で CPU 実行、GPU 使用は明示的にオプトインする必要があります)。
   | ``Solver 2`` (MAGMA) では単一プロセスから使う GPU 枚数です。
   | ``Solver 3`` (ELPA) では 0 で CPU 実行、1 以上で GPU 実行となり、
     プロセスと GPU の対応は ELPA が自動割当します (1 プロセス 1 GPU)。
   | ノードあたりの MPI プロセス数を GPU 枚数に合わせる実行を推奨します。
   | なお ``NGPU`` は使用 GPU 枚数を物理的には制限しません。枚数を厳密に
     制限する場合はジョブスケジューラ側 (``CUDA_VISIBLE_DEVICES`` 等) で
     行ってください。GPU 実行には ELPA 2023.11.001 以降が必要です。
     なお ``Solver 3`` では、行列サイズ（ヒルベルト空間次元）が MPI プロセス
     グリッドの次元（nprow, npcol の最大値）以上である必要があります。
     満たさない場合は起動時にランク数を減らすよう促すエラーで停止します。
   | ``Solver 3`` を複数MPIプロセスで使用する場合、ハミルトニアンは分散
     （ブロックサイクリック）形式で生成・格納されるため、1ランクあたりの
     ピークメモリはおよそ O(N²/P)（N: 行列次元, P: プロセス数）となります。
     プロセス数を増やすことでより大きな次元の全対角化が可能になります。

-  ``ExpecMode``

   **形式 :** int型 (デフォルト値 0)

   | **説明 :** (FullDiag)
     全対角化の物理量 (エネルギー、N、Sz、S2、doublon、Green関数) を
     評価するカーネルを指定します。
   | 0: 従来通りの評価方法。
   | 1: 状態タスク並列評価。各MPIランクが自分が担当する固有状態の
     連続ブロックを独立に評価します (状態ごとの評価ループ中は通信を
     行いません)。集約Green関数出力はランクごとのパーシャルファイルとして
     書き出され、全ランクのマニフェストが成功を報告した時点でランク0が
     最終的な集約ファイルへマージします。
   | 2: トレースカーネル評価。本カーネルは3つの物理量系列に適用されます:
     一体Green関数 (``expec_cisajs`` 相当)、二体Green関数
     (``expec_cisajscktaltdc`` 相当)、そして本バージョンより
     エネルギー・ゆらぎ系 (``var`` 列を含む) です。Green関数については、
     各演算子について基底状態の写像 (行き先の状態と振幅) を1回だけ
     前計算し、所有する全固有状態をその写像で密ループでストリーミング
     評価することで、``ExpecMode 1`` がこの2つの物理量について依然
     支払っている状態ごとの演算子オーバーヘッドを償却します。エネルギー・
     ゆらぎ系については、ハミルトニアンを1ランクあたり1回だけコンパクト
     なCSR (圧縮行格納) 行列へ前計算し、所有する全固有状態をそのCSR
     行列との疎行列ベクトル積でストリーミング評価することで、同様に
     状態ごとの (``mltply`` 型の) 走査オーバーヘッドを償却します。
     ``S2``、``NBodyG``、``AnomalousG`` は本バージョンでも常に
     ``ExpecMode 1`` の経路で評価されます -- これらの物理量のトレース
     カーネル化は将来のフェーズでの拡張候補です。
   | 用語注記: ここでの「トレースカーネル」は、この前計算写像による
     ストリーミング評価手法を指す名称であり、行列のトレース
     :math:`{\rm Tr}(\cdot)` を意味するものではありません。
   | 一体・二体のトレースカーネルが実際に使われるかどうかは、実行ごとに
     1回、(モデル, 物理量) ごとのケイパビリティ表と3つの実行時判定から
     決まり、実行開始時にランク0が物理量ごとに次の ``INFO`` 行で報告
     します (実際のログ出力では行頭に字下げが入ります。以下の ``%s`` は
     ``one-body`` または ``two-body`` に置き換わります)。
   | ``INFO: ExpecMode 2: %s Green functions use the trace kernel.``
   | ``INFO: ExpecMode 2: %s Green functions use the ExpecMode-1 fallback (unsupported model).``
   | ``INFO: ExpecMode 2: %s Green functions use the ExpecMode-1 fallback (no operators of this kind are defined).``
   | ``INFO: ExpecMode 2: %s Green functions use the ExpecMode-1 fallback (result buffer would exceed HPHI_TRACE_BUF_MAX_MB).``
   | ``INFO: ExpecMode 2: two-body Green functions use the ExpecMode-1 fallback (they share their evaluator with three-/four-/six-body Green functions).``
   | エネルギー・ゆらぎ系の判定は独立に行われ、可能な理由は3通りです
     (後述のとおり、この系には「評価器共有」の場合はありません)。判定は
     ランク0が次の専用 ``INFO`` 行で報告します。
   | ``INFO: ExpecMode 2: the energy/fluctuation family uses the trace kernel.``
   | ``INFO: ExpecMode 2: the energy/fluctuation family uses the ExpecMode-1 fallback (the Hamiltonian buffer would exceed HPHI_TRACE_BUF_MAX_MB).``
   | ``INFO: ExpecMode 2: the energy/fluctuation family uses the ExpecMode-1 fallback (the Hamiltonian was read from InputHam).``
   | ``INFO: ExpecMode 2: the energy/fluctuation family uses the ExpecMode-1 fallback (unsupported model).``
   | ``S2``、``NBodyG``、``AnomalousG`` は本バージョンでも無条件に
     ``ExpecMode 1`` の経路のままであり、次の固定行で報告されます。
   | ``INFO: ExpecMode 2: S2, NBodyG, and AnomalousG always use the ExpecMode-1 path in this version.``
   | 一体・二体Green関数のトレースカーネルの対応モデル (本フェーズ時点):
     ``Hubbard``/``HubbardGC`` とスピン1/2の ``Spin``/``SpinGC`` です
     (一般スピン模型 (:math:`S \geq 1` を含む)、``tJ``/``tJGC``、
     ``Kondo``/``KondoGC``、``SpinlessFermion``/``SpinlessFermionGC``
     は未対応で、両物理量とも常に上記の「unsupported model」の行が
     表示されます)。
   | エネルギー・ゆらぎ系のトレースカーネルは、上記のGreen関数カーネル
     よりも広いモデルに対応しています: ``Hubbard``/``HubbardGC``、
     ``tJ``/``tJGC``、``Kondo``/``KondoGC`` (それぞれ粒子数保存の
     カノニカル変種 ``HubbardNConserved``/``tJNConserved``/``KondoNConserved``
     -- ``2Sz`` を省略すると自動的に選択されます -- を含む)、および一般スピン
     (:math:`S \geq 1` を含む) の ``Spin``/``SpinGC`` に対応しており、
     Green関数で対応していた4行に限られません。ただし
     ``SpinlessFermion``/``SpinlessFermionGC`` には対応していません
     (その粒子数・スピンゆらぎのセマンティクスは異なり、カーネルには
     実装されていません)。これらのモデル、および未知のモデルは
     ``ExpecMode 1`` の経路へフォールバックします。
   | Green関数については、対応モデルであっても、各物理量の結果は、決まった
     順序で評価される最大3つの実行時要因のいずれか一つによって決まります
     (これらは互いに排他的になるよう構成されており、独立に判定される
     わけではありません)。(a) 二体Green関数のみに適用される評価器共有
     規則 -- 最初に判定されます。二体Green関数は ThreeBodyG/FourBodyG/
     SixBodyG (N体) のGreen関数と評価器を共有しているため、これらの
     いずれかが定義されている場合、二体物理量はそれらと一緒にフォール
     バックします (各出力ファイルの書き手を常に一意に保つためです。
     そうしないとフォールバックループがN体出力を黙って落とすか、
     トレースカーネルが二体ファイルを二重に書き込んでしまいます)。
     一体物理量は規則(a)の影響を受けません。(b) 演算子なしチェック --
     次に判定されます。この実行でその種類の演算子が1つも定義されて
     いない場合 (例: ``TwoBodyG``/``CisAjtCkuAlvDC`` が0個)、その物理量
     はストリーミングすべき対象がないためフォールバックします。この
     判定は下記メモリゲートより先に行われるため、演算子が空のテーブル
     がメモリ上限超過と誤って報告されることはありません。(c) メモリ
     ゲート -- 最後に判定されます ((a)・(b) のいずれにも該当しなかった
     場合のみ到達します)。その物理量の結果バッファが
     ``HPHI_TRACE_BUF_MAX_MB`` (環境変数。MiB単位の上限を [1, 1048576]
     の整数で指定、デフォルト1024。この上限は1MPIランクかつ1物理量
     あたりの結果バッファのみに適用され、``ExpecMode`` 2の実行に限り
     ランク0で環境から読み取られ全ランクへブロードキャストされる
     ため、起動環境にのみ設定すれば十分です) を超える場合、その物理量
     は ``ExpecMode 1`` へフォールバックします。
   | エネルギー・ゆらぎ系については、可能な理由はちょうど3つで、この
     順序で判定されます。(a) ``InputHam`` チェック -- 最初に判定され
     ます。この実行のハミルトニアンが ``InputHam`` (``InputHam 1``)
     で読み込まれた場合、トレースカーネルはモデル定義から再列挙して
     一致するハミルトニアンを再構築することができません (実際に対角化
     された行列ではなく、モデル定義から改めて導出した行列になって
     しまうためです)。そのためエネルギー系は無条件でフォールバック
     します。(b) 未対応モデルチェック -- 次に判定されます。モデルが
     上記の対応モデルのいずれでもない場合 (すなわち
     ``SpinlessFermion``/``SpinlessFermionGC``、または未知のモデルの
     場合)、エネルギー系はフォールバックします。(c) 上記と同じ
     ``HPHI_TRACE_BUF_MAX_MB`` メモリゲート -- 最後に判定されます
     ((a)・(b) のいずれにも該当しない場合のみ到達します)。この上限は、
     エネルギー系については1ランクあたりのハミルトニアンバッファ、
     すなわちコンパクトなCSR (圧縮行格納) 行列 (おおよそ
     :math:`24 \times \mathrm{nnz}` バイト。ここで nnz は makeHam が
     このランクで発行する行列要素数で、バッファ容量とゲートはこれに
     合わせて確保・判定されます。重複を合算した後の要素数
     ``rowptr[N]`` はこれより小さくなり得ます) にも適用されます。
     見積もられたCSRサイズ
     が上限を超える場合、エネルギー系は ``ExpecMode 1`` へフォール
     バックします。Green関数のカーネルとは異なり、エネルギー系には
     評価器共有の場合 (他の常時フォールバック物理量と評価器を共有して
     いません) はありません。
   | メモリゲートによるフォールバックが表示されたがトレースカーネルを
     使いたい場合は、``HPHI_TRACE_BUF_MAX_MB`` を1ランクあたりの利用
     可能メモリの範囲で引き上げてください。なお、分散保持される固有
     ベクトルとは異なり、CSRハミルトニアンは各ランクに完全複製される
     ため、MPIランク数を増やしてもCSRは小さくなりません (理由は
     :ref:`Sec:ParallelFullDiag` を参照)。キャップを引き上げるか、表示
     された ``ExpecMode 1`` フォールバック (結果は同一) を受け入れるか
     の2択になります。
   | 有効条件: ``ExpecMode`` を 0 以外にする場合、``CalcType`` = 2
     (全対角化) かつ ``Solver`` 1 (ScaLAPACK) または 3 (ELPA) である
     必要があります。それ以外の組合せ (``CalcType`` または ``Solver``
     が異なる場合) は起動時にエラーとして拒否されます。MPIプロセス数が
     1の場合は自動的に0へ降格されます (1プロセスの場合は結果がどちら
     でも同一になるため)。この際、次のメッセージが表示されます
     (実際のログ出力では行頭に字下げが入ります)。
   | ``INFO: ExpecMode reverts to 0 for a single process (results are identical).``
   | 保証: ``ExpecMode`` は評価の速度のみを変え、物理量の値は変わりません
     -- ``ExpecMode`` 0、1、2 は浮動小数点の丸め誤差の範囲内で同一の結果を
     与えます (カーネルにより総和の順序が異なるため、ビット単位で完全に
     一致するわけではありません)。これは ``var`` 列にも当てはまります --
     ``var`` はエネルギー・ゆらぎ系の一部であるため、本バージョンでは
     カーネルが有効な場合は系の他の量と共にトレースカーネルで計算され、
     フォールバック時は ``ExpecMode 1`` の経路で計算されます。いずれの
     場合も ``var`` は :math:`\langle H^2 \rangle` を格納するという
     フィールド契約は変わりません (下流で :math:`\langle H \rangle^2`
     を差し引いて分散を得ます)。
   | メモリ: ``ExpecMode 1``/``2`` は ``Solver 3`` が使用する分散固有
     ベクトル格納領域とほぼ同じ大きさの状態パネル (1ランクあたり
     O(N²/P)) を追加で保持します。さらに ``ExpecMode 2`` では、
     トレースカーネルを使用する物理量ごとに、上記の
     ``HPHI_TRACE_BUF_MAX_MB`` で上限を定めたバッファを保持します --
     一体・二体Green関数については結果バッファ、エネルギー・ゆらぎ系
     については上記の1ランクあたりCSRハミルトニアンバッファ (おおよそ
     :math:`24 \times \mathrm{nnz}` バイト) です。``HPHI_TRACE_BUF_MAX_MB``
     は物理量ごとのしきい値であり、各物理量のバッファに対して個別に
     判定されます。同時に存在するトレースバッファの合計に対する上限
     ではありません -- 一体の結果バッファ、二体の結果バッファ、
     エネルギーのCSRはそれぞれが上限まで大きくなり得るため、それらの
     合計は上限を超え得ます。一度だけ行われる再分散のあいだは元の格納
     領域と新しいパネルが両方存在するため、一時的なピークは1ランク
     あたりおよそ 2xO(N²/P) となり、再分散後 (元の格納領域を解放した
     後) は O(N²/P) にトレースバッファ分を加えた程度に戻ります
     (``ExpecMode 0`` との差はトレースバッファ分のみです)。
   | 利用指針: 固有状態数やGreen関数の観測量が多い大規模マルチノードの
     ``Solver 3`` (ELPA) または ``Solver 1`` (ScaLAPACK) 実行では、
     全固有状態を全ランクで重複して評価する ``ExpecMode 0`` がボトル
     ネックになる場合に ``ExpecMode 1`` または ``2`` を推奨します。
     ``ExpecMode 2`` は、上記の対応モデルにおいて一体・二体Green関数が
     多い FullDiag ワークロードと、モデルを問わずエネルギー・ゆらぎ系の
     評価が多いワークロード (エネルギー系のトレースカーネルはGreen関数
     カーネルの対応4行に限定されません) の双方について、状態ごとの
     オーバーヘッドをさらに償却するよう設計されており、そのような
     ワークロードでは ``ExpecMode 1`` と同等以上に高速であることが
     期待されます。それ以外 (小規模系や1プロセス実行を含む) は
     デフォルトの ``ExpecMode 0`` のままで構いません。
   | 注 (挙動修正): フェーズ3aより、分散FullDiag実行 (``Solver`` 1 または
     3、MPIプロセス数が2以上) では ``ExpecMode 0`` でもランク0でS2と
     Szを計算するようになりました -- これまでこれらの分散実行ではS2と
     Szがゼロ埋めされ、S2列を含まない短縮形式のstdout進捗行が出力されて
     いました。stdout進捗行は、``Solver``/``ExpecMode`` の組合せに
     依らず、常にS2列を含む1プロセス (逐次) 実行と同じ形式になりました。
     これは ``ExpecMode`` の値によらない、意図的な修正です。

-  ``MatvecMode``

   **形式 :** int型 (デフォルト値 0)

   | **説明 :** (Lanczos, CG, TPQ, cTPQ, FullDiag, 時間発展)
     ハミルトニアンをベクトルに掛ける方法を指定します。
   | 0: その場で計算します (従来の動作)。掛け算のたびに、ハミルトニアンの
     各項を全ての基底状態に作用させます。
   | 1: 計算の前にハミルトニアンを一度だけ疎行列 (圧縮行形式。FullDiag と
     同じ行列要素から作ります) として作り、掛け算を疎行列とベクトルの積で
     行います。項の数が多く (一般の ``InterAll`` など)、非ゼロの行列要素の
     数が項の作用の回数よりずっと少ないときに速くなります。FullDiag では、
     各固有状態のエネルギーと揺らぎの評価が速くなります。結果は
     ``MatvecMode 0`` と丸め誤差の範囲で同じです。
   | 条件: 対称性の基底 (``TransSym``) を使わない、``Boost`` を使わない、
     スペクトル計算 (``CalcSpec``) をしない、``InputHam 0``、ハミルトニアンが
     時間に依存しない (レーザーや時間依存の項を使う時間発展は対象外)。
     1 プロセスでは Lanczos, CG, TPQ, cTPQ, FullDiag, 時間発展の全てで
     使えます。条件を満たさないときは ``MatvecMode 0`` で計算し、
     次の行を出力します。
   | ``INFO: MatvecMode reverts to 0 (<reason>); using on-the-fly multiplication.``
   | MPI 並列: 2 プロセス以上では、``MatvecMode 1`` は標準の S=1/2 の
     ``Spin`` モデル (一般スピンや ``SpinGC`` は不可) で、Lanczos, CG, TPQ,
     cTPQ, 時間依存の項のない時間発展に使えます。MPI での FullDiag は
     使えません (全プロセスで ``MatvecMode 0`` になります)。プロセスをまたぐ
     項は、``Exchange`` と、``InterAll`` のうち Sz を保存するスピン交換の組で、
     プロセスに分配されたサイトのうち 1 つまたは 2 つに作用するものに
     対応します。それ以外のプロセスをまたぐ項 (そのようなサイトに作用する
     ``PairLift``, ``PairHopping``, 一般の transfer, ``NBodyInterAll`` など) は
     使えません。使えない場合は、全プロセスで ``MatvecMode 0`` で計算し、
     上の ``INFO`` 行を 1 回出力します。各プロセスは自分の分の行列を持ちます。
     プロセス内の項のブロックと、ベクトルの要素をやり取りする相手のプロセスごと
     のブロックです。掛け算では、この通信とプロセス内の積を重ねて行います。
     相手のブロックは届いた順に足すため、結果の丸め誤差は呼び出しごとに
     変わることがあります。
   | メモリ: 疎行列は非ゼロ要素 1 つあたり 24 バイト (ほかに 1 行あたり
     8 バイト) を使います。作る途中では、重複をまとめる前の項の作用の回数で
     ピークが決まります。上限はプロセスごとの値で、環境変数
     ``HPHI_MATVEC_CSR_MAX_MB`` (MB 単位) が設定されていればその値、
     なければノードの物理メモリの半分をそのノード上のプロセス数で割った値です。
     MPI では、プロセスのブロック、添字のリスト、通信用バッファを合わせて
     数えます。1 つでも上限を超える (または確保できない) プロセスがあれば、
     全プロセスがその場で計算する方法に戻し、次の行を出力します。
   | ``INFO: MatvecMode 1: the stored matrix would exceed the memory limit (... MB) or could not be allocated; using on-the-fly multiplication.``
   | 疎行列を作ったときは、次元、非ゼロ要素の数、大きさを出力します。
   | ``INFO: MatvecMode 1: Hamiltonian stored as a sparse matrix (dimension ..., ... nonzeros, ... MB).``
   | ``CalcTimer.dat`` には、作る時間 (``MatvecMode 1 sparse Hamiltonian build``)
     と積の時間 (``stored sparse matrix-vector product``) が出ます。
   | 2 プロセス以上のときは、上の行は最初のプロセスの次元、非ゼロ要素の数、
     大きさで、続けて全プロセスをまとめた次の行を出力します。
   | ``INFO: MatvecMode 1 over MPI: <n> partner blocks per rank (max), <m> nonzeros in total, <x> MB on the largest process.``
   | ``<n>`` は 1 プロセスあたりの相手プロセスの数の最大値 (プロセスをまたぐ項が
     2 つのプロセスをつなぐ違い方ごとに、相手が 1 つ)、``<m>`` は全プロセスの全ブロックの
     非ゼロ要素の数、``<x>`` は 1 プロセスが持つデータの大きさの最大値です。
   | いずれかのプロセスで環境変数 ``HPHI_MATVEC_CSR_SELFCHECK=1`` を
     設定すると、全プロセスで自己検査を行います。
     乱数ベクトルに疎行列を掛けた結果と、その場で計算した結果を比べ、
     ベクトルの差の最大値 (全プロセスでの最大) と期待値 <v|H|v> の差を
     次の行に出力します。
   | ``INFO: MatvecMode 1 self-check: max |H v (stored) - H v (on the fly)| = ..., |prdct difference| = ...``



SpinGCの対称性セクター指定
~~~~~~~~~~~~~~~~~~~~~~~~~~

``TransSym`` と ``CalcModel=4`` は、固定Szのないスピン1/2で
``CalcType=0,1,2,3,4,5`` に対応します。基底状態計算はCG（3）を使います。
FullDiag（2）はSolver 0/1/3（LAPACK/ScaLAPACK/ELPA）を使い、指定した相関と
全固有状態（ ``OutputEigenVec=1`` ）を出力できます。MAGMA、ベクトル入力、
Hamiltonian入出力、非serial ExpecModeは非対応です。
CGはsectorベクトルの読込・出力に対応し、TEは読込必須、出力任意です。
どちらもFullDiagの固有状態を読み込めます。
読込は新しい評価・時間列を開始する操作です。これとは別にCG、TPQ、cTPQ、
TimeEvolutionはprocess数を変更したv3 solver継続に対応し、sector metadata layout
0/1の変更も許します。
FullDiagとLanczosはこのsector継続経路を使いません。機能表と実行可能なexpert入力例は
:ref:`Subsec:TransSym` を参照してください。

.. raw:: latex

   \newpage
