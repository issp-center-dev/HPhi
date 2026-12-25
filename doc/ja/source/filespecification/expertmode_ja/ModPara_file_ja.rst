.. highlight:: none

.. _Subsec:modpara:

ModParaファイル
~~~~~~~~~~~~~~~

| 計算で使用するパラメータを指定します。以下のようなフォーマットをしています。

::

    --------------------
    Model_Parameters   0
    --------------------
    HPhi_Cal_Parameters
    --------------------
    CDataFileHead  zvo
    CParaFileHead  zqp
    --------------------
    Nsite          16   
    Ncond          16    
    2Sz            0    
    Lanczos_max    1000 
    initial_iv     12   
    exct           1    
    LanczosEps     14   
    LanczosTarget  2    
    LargeValue     12   
    NumAve         5    
    ExpecInterval  20   

ファイル形式
^^^^^^^^^^^^

以下のように行数に応じ異なる形式をとります。

-  1 - 5行: ヘッダ(何が書かれても問題ありません)。

-  6行: [string01] [string02]

-  7 - 8行: ヘッダ(何が書かれても問題ありません)

-  9行以降: [string01] [int01]

各項目の対応関係は以下の通りです。

-  :math:`[`\ string01\ :math:`]`

   **形式 :** string型 (固定)

   **説明 :** キーワードの指定を行います。

-  :math:`[`\ string02\ :math:`]`

   **形式 :** string型 (空白不可)

   **説明 :** アウトプットファイルのヘッダを指定します。

-  :math:`[`\ int01\ :math:`]`

   **形式 :** int型 (空白不可)

   **説明 :** キーワードでひも付けられるパラメータを指定します。

使用ルール
^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  9行目以降ではキーワードを記載後、半角空白を開けた後に整数値を書きます。

-  行数固定で読み込みを行う為、パラメータの省略はできません。

 

キーワード
^^^^^^^^^^

以下、共通パラメータと各手法毎に必要なパラメータを記載します。

 

共通パラメータ
^^^^^^^^^^^^^^

-  ``CDataFileHead``

   **形式 :** string型 (空白不可)

   **説明 :**
   アウトプットファイルのヘッダ。例えば、一体のGreen関数の出力ファイル名が\ **xxx\_Lanczos\_cisajs.dat**\ として出力されます(xxxに\ ``CDataFileHead``\ で指定した文字が記載)。

-  ``CheckpointInterval``

   **形式 :** int型 (0以上 ``INT_MAX`` 未満、デフォルト値 0)

   **説明 :** CG、mTPQ、cTPQのv3継続checkpoint周期です。0は終端だけで
   書きます。正の値には ``ReStart=1`` または2が必要です。TimeEvolutionでは
   使わず、``OutputInterval`` を使います。

-  ``RestartSourceRanks``

   **形式 :** int型 (0以上 ``INT_MAX`` 未満、デフォルト値 0)

   **説明 :** restart/import fileに期待するMPI process数です。0は現在の
   process数をlegacy raw fileのsource数として扱います。legacy raw file一式を
   異なるprocess数で読む場合は、このparameterに保存時のrank file数を必ず指定し、
   要素数0のrankを含む全fileを残してください。v3とsector v1/v2は保存process数を
   自己記述し、自動的に再配置します。v3継続ではこのparameterを無視して各manifest行の
   process数を使うため、TPQ/cTPQの一部sampleだけがv3へ移行済みでも再開できます。
   v3およびsector v1/v2の状態importでは指定は任意ですが、正の値を指定した場合は
   headerのprocess数と一致する必要があります。

-  ``Nsite``

   **形式 :** int型 (自然数)

   **説明 :** サイト数を指定する整数。

-  ``Ncond``

   **形式 :** int型 (非負整数)

   **説明 :**
   伝導電子数を指定する整数。グランドカノニカルの場合には使用されません。

-  ``2Sz``

   **形式 :** int型 (非負整数)

   **説明 :**
   :math:`2S_z`\ を指定する整数。グランドカノニカルの場合には使用されません。電子系、近藤格子模型で\ :math:`S_z`\ 保存の計算を行う場合には\ ``Ncond``\ を指定する必要があります。\ ``CalcModel`` = 0（電子系 Hubbard 模型）において\ ``2Sz``\ を指定せず\ ``Ncond``\ のみを与えると、電子数を固定しつつ\ :math:`S_z`\ を自由とする\ ``HubbardNConserved``\ 模型が選択されます。これは 2Sz 非保存（スピン交差）系の一体励起非対角（ブラ・ケット）動的グリーン関数で用いるセクターです。

-  ``ParticleParity``

   **形式 :** int型 (0、1、-1)

   **説明 :**
   HubbardGCまたはSpinlessFermionGCの対称性セクター（\ ``TransSym``\ ）で、すべての粒子数（0、既定値）、偶数の\ :math:`N`\ （1）、奇数の\ :math:`N`\ （-1）を選びます。それ以外の値と、\ ``TransSym``\ なしまたは他の模型での0以外の値は拒否します。

-  ``SpinFlipParity``

   **形式 :** int型 (0、1、-1)

   **説明 :**
   スピン1/2のSpinGC、または\ ``2Sz=0``\ のSpinの対称性セクター（\ ``TransSym``\ ）で、全スピン反転\ :math:`P_x=\prod_i\sigma^x_i`\ の固有値\ :math:`p=+1`\ （1）または\ :math:`p=-1`\ （-1）を選びます。0（既定値）では\ :math:`P_x`\ を使いません。それ以外の値と、\ ``TransSym``\ なし、他の模型、\ :math:`S_z\neq 0`\ での0以外の値は拒否します。\ :ref:`Subsec:TransSymSpinFlip`\ を参照してください。

-  ``initial_iv``

   **形式 :** int型 (整数)

   **説明 :** 初期条件のベクトルを与えます。

   -  Lanczos法, CG法

      -  カノニカル集団かつ ``initial_iv`` :math:`\geq 0`\ の場合

         ノンゼロの成分が指定されます。

      -   ``initial_iv`` :math:`< 0`\ の場合

         乱数のシードが指定され、全ての成分に対して係数がランダムに与えられます。なお、グランドカノニカルの場合は初期状態として多くの状態を持つよう、こちらの様式が適用されます。

   -  TPQ法

      乱数のシードが指定され、全ての成分に対して係数がランダムに与えられます。

   初期ベクトル設定の詳細については、:ref:`Ch:Algorithm` を参照ください。

-  ``CalcHS``

   **形式 :** int型 (自然数)

   **説明 :**
   ``CalcHS=1``\ ではビット操作による高速化アルゴリズムを使用します
   (詳細は http://www.pasums.issp.u-tokyo.ac.jp/wp-content/themes/HPhi/media/develop/tips.pdf を参照)。
   ``CalcHS=2``\ は ``CalcHS=1`` の ``sdim = 2^Nsite`` 外側ループを回避する
   代替の列挙経路で、一部の大きな sector で有効です。ただし現在の実装では
   補助の index 配列 (``list_2_1`` / ``list_2_2`` / ``list_jb``) は依然 ``O(sdim)`` で
   確保され、Hubbard 分岐では ``O(idim_max)`` の一時 sort buffer も使用するため、
   メモリ面だけで大規模系を解決するものではありません。
   ``CalcHS=2``\ は現時点で ``Hubbard`` と ``HubbardNConserved`` モデルでのみ利用可能で、
   それ以外のモデル (例: ``Kondo``, ``Spin``) で指定した場合はエラーになります。
   デフォルト値は 1 です。

 

Lanczos法で使用するパラメータ
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

-  ``exct``

   **形式 :** int型 (自然数)

   **説明 :** Lanczos法で求める固有ベクトルの番号を指定する整数。
   例えば、1なら基底状態のベクトル、2なら第一励起状態のベクトルを求めます。

-  ``Lanczos_max``

   **形式 :** int型 (自然数)

   **説明 :** Lanczosステップを行う回数の最大値を与えます。
   指定した精度内で収束した場合には、これより短い回数で終了します。
   この回数以内で収束しない場合はエラー終了します。
   legacy Lanczosリスタートでは、\ ``Lanczos_max``\ は絶対的な最終stepではなく、
   保存stepからの**追加**step数です。

-  ``LanczosEps``

   **形式 :** int型 (自然数)

   **説明 :** Lanczos法の収束判定条件を指定する整数。
   一つ前のステップの固有値との相対誤差が,
   :math:`10^{- {\rm LanczosEps}}`\ 以下になった場合に収束したと判定します。

-  ``LanczosTarget``

   **形式 :** int型 (自然数)

   **説明 :**
   何番目の固有値でランチョスの収束判定を行うかを指定する整数。1なら基底状態。2なら第一励起状態を示します。

 

CG法で使用するパラメータ
^^^^^^^^^^^^^^^^^^^^^^^^

-  ``PreCG``

   **形式 :** int型（0または1、デフォルトは0）

   **説明 :** 1でLOBPCGの対角前処理を有効にし、0で無効にします。
   有効な場合は、シフトに使うサイトあたりのエネルギースケールを
   ``LargeValue`` で指定します。
   :ref:`N体項を追加してCG法で計算する場合 <nbodyinterall_cg>` を参照してください。

-  ``exct``

   **形式 :** int型 (自然数)

   **説明 :** 求める固有ベクトルの本数を指定します。

-  ``Lanczos_max``

   **形式 :** int型 (自然数)

   **説明 :** CG法を行う際のステップ数の最大値を与えます。
   指定した精度内で収束した場合には、これより短い回数で終了します。
   この回数以内で収束しない場合はエラー終了します。
   legacy LOBPCGリスタートでは、\ ``Lanczos_max``\ は保存点からの
   追加反復数です。v3 CG継続では絶対的な最終反復labelです。保存した次labelより
   小さい場合は反復せず復元vectorを評価します。この上限no-opは現在の収束を主張しません。

-  ``LanczosEps``

   **形式 :** int型 (自然数)

   **説明 :** CG は残差の最大値を固有値の大きさに応じたしきい値と比較します。
   判定式と相関の確認例は :ref:`cg-correlation-convergence` を参照してください。

 

TPQ法で使用するパラメータ
^^^^^^^^^^^^^^^^^^^^^^^^^

-  ``Lanczos_max``

   **形式 :** int型 (自然数)

   **説明 :** TPQ法の総ステップ数を与えます。
   TPQ/cTPQリスタートでも絶対的な総step数を表します。保存した次step以下も有効な
   no-opで、時系列行を追加せずcheckpointを書き直さずに復元状態を評価します。

-  ``LargeValue``

   **形式 :** double型 (実数)

   **説明 :**
   TPQで使用する\ :math:`l-\mathcal H/N_{s}`\ の\ :math:`l`\ を指定する実数。
   cTPQ計算では, :math:`l` は虚時間発展の刻み幅として使われます(:math:`\Delta\tau=1/l`). 
   cTPQ計算の詳細は :ref:`Ch:algorithm` を参照してください.

-  ``NumAve``

   **形式 :** int型 (自然数)

   **説明 :** 独立なrunを何回行うかを指定する整数。

-  ``ExpecInterval``

   **形式 :** int型 (自然数)

   **説明 :**
   相関関数の計算を何回のTPQステップおきに行うかの指定する整数。
   頻度を上げると計算コストが増大するので注意してください。

*  ``ExpandCoef``

   **Type :** Int (自然数)

   **Description :** cTPQ計算における展開次数を指定する整数です(:math:`n_{\rm max}`);

   .. math:: U(\Delta\tau) = \sum_{n=0}^{n_{\rm max}}\frac{1}{n!}\left(-\frac{\Delta\tau}{2}\mathcal{H}\right)^n .

   詳しくは, :ref:`Ch:algorithm` を参照してください.

 

動的グリーン関数の計算で使用するパラメータ
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

-  ``OmegaOrg``

   **形式 :** complex型 (複素数)

   **説明 :**
   動的グリーン関数を計算する際の振動数\ :math:`\omega`\ の原点を指定します。
   スペース区切りで実部、虚部の順に指定し、虚部がない場合は実数として扱います。

-  ``OmegaIm``

   **形式 :** double型 (実数)

   **説明 :**
   動的グリーン関数を計算する際の振動数\ :math:`\omega`\ の中心点の虚部を指定します。
   中心点\ ``OmegaOrg``\ が指定されている場合は\ ``OmegaOrg``\ に虚部\ ``OmegaIm``\ を加えます。

-  ``OmegaMax``

   **形式 :** complex型 (複素数)

   **説明 :**
   動的グリーン関数を計算する際の振動数\ :math:`\omega`\ の終点を指定します。
   終点は\ ``OmegaOrg``\ :math:`+`\ ``OmegaMax``\ で与えられます。
   スペース区切りで実部、虚部の順に指定し、虚部がない場合は実数として扱います。

-  ``OmegaMin``

   **形式 :** complex型 (複素数)

   **説明 :**
   動的グリーン関数を計算する際の振動数\ :math:`\omega`\ の始点を指定します。
   始点は\ ``OmegaOrg``\ :math:`+`\ ``OmegaMin``\ で与えられます。
   スペース区切りで実部、虚部の順に指定し、虚部がない場合は実数として扱います。
   :ref:`FullDiagのスペクトル計算 <fulldiag-spectrum>` では、ModParaに ``OmegaMin`` と ``OmegaMax`` の両方が必要です。

-  ``NOmega``

   **形式 :** int型 (自然数)

   **説明 :**
   動的グリーン関数を計算する際の振動数の刻み幅\ :math:`\Delta \omega = (`
   ``OmegaMax``-
   ``OmegaMin``\ :math:`)/N_{\omega}`\ を与えるための整数。振動数は\ :math:`z_n=`\ ``OmegaOrg``\ :math:`+`\ ``OmegaMin``\ :math:`+ \Delta \omega \times n`\ で与えられます。

-  ``SpectrumLoopExct``

   **形式 :** int型 (デフォルト値: 0)

   **説明 :**
   動的グリーン関数の計算を、内部で複数の固有状態についてループさせる際の
   固有状態数を指定します。値を\ :math:`N>0`\ とすると、スペクトル計算は
   固有ベクトル\ ``eigenvec_0`` ... ``eigenvec_``\ :math:`(N-1)`\ を順番に
   読み込み(このため\ ``SpectrumVec``\ にはそれらが共有する\ *ベース名*\ 、
   例えば\ ``zvo_eigenvec``\ を指定します)、各固有エネルギー
   :math:`E_n`\ (\ ``**_energy.dat``\ から読み込み)をその状態のスペクトルシフト
   ``OmegaOrg``\ の実部として用い(シフトの虚部はそのまま使います)、固有状態ごとに
   ``**_DynamicalGreen_``\ :math:`n`\ ``.dat``\ を1つずつ出力します。
   これにより、エネルギーの低い方から\ :math:`N`\ 個の固有状態の
   スペクトルを1回の実行でまとめて計算できます(典型的には有限温度の
   ボルツマン重み付きスペクトルを構成するために用います)。
   :math:`N`\ は計算済みの固有状態数\ ``exct``\ 以下である必要があります。
   値\ :math:`0`\ (デフォルト)では、\ ``SpectrumVec``\ で指定した
   単一の固有ベクトルを用いる従来の動作になります。本モードは
   ``CalcSpec=Normal``\ が必須で、\ ``OutputExVec=1``\ とは併用できません
   (固有状態ごとの励起ベクトルが互いに上書きされるため)。

-  ``SpectrumNumOp``

   **形式 :** int型 (デフォルト値: 1)

   **説明 :**
   1回の\ ``SpectrumLoopExct``\ 実行でまとめて評価する励起演算子セット(単一励起
   または対励起)の数を指定します。値を\ :math:`M>1`\ とすると、各固有ベクトルは固有状態ごとに
   1回だけ読み込まれ、その固有ベクトルから\ :math:`M`\ 個の演算子セットすべての
   スペクトルを計算します(固有状態ループの内側で演算子をループ)。これにより
   演算子ごとに固有ベクトルを読み直す必要がなくなります。演算子セット\ ``0``\ は
   namelist の\ ``SingleExcitation``\ ファイルから、セット\ ``1``\ ...
   :math:`(M-1)`\ は実行ディレクトリの\ ``single_ex_1.def``\ ...
   ``single_ex_``\ :math:`(M-1)`\ ``.def``\ から読み込みます。\ ``SingleExcitation``\ の
   代わりに\ ``PairExcitation``\ を用いる場合は、セット\ ``0``\ を\ ``PairExcitation``\
   ファイルから、セット\ ``1``\ ... :math:`(M-1)`\ を\ ``pair_ex_1.def``\ ...
   ``pair_ex_``\ :math:`(M-1)`\ ``.def``\ (\ ``PairExcitation``\ ファイルと同じ形式)から
   読み込みます。すべてのセットは
   **同一**\ の Hilbert セクター(電子数・スピンの変化が同じ)に写像される必要が
   あり、実行時に検査されます。セット\ :math:`m`\ ・固有状態\ :math:`n`\ の出力は
   ``**_DynamicalGreen_``\ :math:`n`\ ``_``\ :math:`m`\ ``.dat``\ に書き出されます。
   本オプションは\ ``SpectrumLoopExct``\ :math:`>0`\ と併用したときのみ有効で、
   ``SingleExcitation``\ と\ ``PairExcitation``\ のどちらか一方(両方は不可)が必要です。単独で(単一の
   bra と組み合わせて)用いると対角スペクトルを計算します。演算子セットを bra
   (非対角)励起演算子と組み合わせる場合は、\ ``SpectrumNumBra``\ :math:`>1`\ を
   有効にして ket と bra のセットを組み合わせます。デフォルト\ :math:`1`\ では
   単一演算子の動作になります。

-  ``SpectrumNumBra``

   **形式 :** int型 (デフォルト値: 1)

   **説明 :**
   1回のシフト型 BiCG 解を射影する\ **bra(左側)**\ 励起演算子セットの数を
   指定します(Komega の多ベクトル射影機能 ``nl`` を利用)。値を\ :math:`B>1`\ と
   すると、各\ ``(固有状態, ket 演算子)``\ の BiCG 解を再利用して\ :math:`B`\ 個の
   bra セットすべてに射影します。これにより非対角グリーン関数に必要な BiCG 解の
   数が\ :math:`n_{\rm orb}^2`\ から\ :math:`n_{\rm orb}`\ に減ります。bra セット
   ``0``\ は namelist の\ ``SingleExcitationBra``\ ファイルから、セット\ ``1``\ ...
   :math:`(B-1)`\ は実行ディレクトリの\ ``single_ex_bra_1.def``\ ...
   ``single_ex_bra_``\ :math:`(B-1)`\ ``.def``\ から読み込みます。対励起の場合は、bra
   セット\ ``0``\ を\ ``PairExcitationBra``\ ファイルから、セット\ ``1``\ ... :math:`(B-1)`\ を
   ``pair_ex_bra_1.def``\ ... ``pair_ex_bra_``\ :math:`(B-1)`\ ``.def``\ から読み込みます。すべての bra
   セットは ket と\ **同一**\ の励起 Hilbert セクターに写像される必要があります。
   ket 演算子\ :math:`m`\ ・bra セット\ :math:`b`\ ・固有状態\ :math:`n`\ の出力は
   ``**_DynamicalGreen_``\ :math:`n`\ ``_``\ :math:`m`\ ``_``\ :math:`b`\ ``.dat``\ に
   書き出されます(multi-bra モードでは演算子フィールドが常に付与されます)。
   本オプションは\ ``SpectrumLoopExct``\ :math:`>0`\ と併用したときのみ有効で、
   シフト型 BiCG ソルバ(\ ``CalcType=CG``\ )、\ ``CalcSpec=Normal``\ 、および
   ``SingleExcitation``\ ket と namelist の\ ``SingleExcitationBra``\ 、または
   ``PairExcitation``\ ket と namelist の\ ``PairExcitationBra``\ (bra セット\ ``0``\ )が
   必要です。\ ``SpectrumNumOp``\ と
   組み合わせ可能です(ket :math:`\times` bra のグリッド全体を1回の実行で評価)。
   デフォルト\ :math:`1`\ では単一 bra の動作になります。

-  ``SpectrumBlock``

   **形式 :** int型 (デフォルト値: 0)

   **説明 :** 1 の場合、\ ``SpectrumNumOp`` の演算子セットのケットを右辺として、固有状態ごとに1回の
   シフト型ブロックBiCG法で解きます(演算子セットごとにシフト型BiCG法で解く代わり)。出力されるファイルは同じです。
   :ref:`Subsec:modpara_block` を参照してください。デフォルト\ :math:`0`\ では1つずつ解きます。

-  ``SpectrumProjectWindow``

   **形式 :** double型 (デフォルト値: 0)

   **説明 :**
   射影つき有限温度スペクトルのエネルギー窓\ :math:`\Delta`\ を指定します。
   :math:`\Delta>0`\ とすると、各固有状態\ :math:`n`\ について、計算済みの固有状態
   :math:`m`\ のうち\ :math:`|E_m-E_n|<\Delta`\ を満たすもの(\ :math:`n`\ 自身を含む)の
   成分を、BiCG で解く前に ket :math:`A|n\rangle`\ と bra :math:`B_b|n\rangle`\ から
   取り除きます。すなわち\ :math:`Q=1-\sum_m|m\rangle\langle m|`\ として
   :math:`\langle n|B_b^{\dagger}Q(z-H)^{-1}QA|n\rangle`\ を計算します。取り除いた項は
   ``**_ProjectedWeight_``\ :math:`n`\ ``_``\ :math:`op`\ ``_``\ :math:`b`\ ``.dat``\ に
   出力され(\ :ref:`DynamicalGreen <Subsec:dynamicalG>`\ を参照)、元のスペクトルは
   :math:`G(z)=G_Q(z)+\sum_m w_m/(z-E_m)`\ で復元できます(\ :math:`z`\ はそこに書いたとおりシフトの
   虚部を含みます)。窓の中の\ :math:`z=E_m`\ の極が
   取り除かれるため、\ :math:`z=E_n`\ の近く(例えば感受率でのボソン松原振動数 0)でも、ごく小さな
   虚部をつければ(例えば ``OmegaMin`` = (0, 1e-8))スペクトルを評価できます。固有ベクトルの有限の精度の
   ため射影した状態の成分がわずかに残るので、虚部がちょうど 0 の\ :math:`z=E_n`\ は勧めません。窓の中の固有状態はすべて計算済み(\ ``exct``\ )である必要があり、
   ある状態の窓が計算済みの最も高い固有状態に達した場合は警告を出します。本オプションには
   ``SpectrumLoopExct``\ :math:`>0`\ 、\ ``SpectrumNumBra``\ :math:`>1`\ 、および
   Hilbert 空間を変えない励起演算子(例えば HubbardGC での対励起)が必要です。
   デフォルト\ :math:`0`\ では射影しません。

 

.. _Subsec:modpara_block:

シフト型ブロックBiCG法(複数の演算子を1回で解く)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``SpectrumLoopExct`` :math:`>0`\ 、\ ``SpectrumNumOp`` :math:`=M>1` の場合、各固有状態 :math:`|n\rangle` について
:math:`M` 個の演算子セットのグリーン関数

.. math::

   G_{ba}(z) = \langle n|B_b^{\dagger}\,(z-{\cal H})^{-1} A_a|n\rangle ,
   \qquad a = 0, \ldots, M-1

を計算します。ブラ演算子 :math:`B_b` は ``SpectrumNumBra`` :math:`>1` で指定したもので、
指定しない場合は :math:`B=A_a` (対角成分のみ)です。
デフォルトでは、線形方程式 :math:`(z-{\cal H})|x_a\rangle = A_a|n\rangle` をシフト型BiCG法で1つずつ解きます。
``SpectrumBlock`` = 1 とすると、\ :math:`M` 個のケット :math:`A_a|n\rangle` を右辺として、
:math:`K\omega` ライブラリのシフト型ブロックBiCG法で1回で解きます。すべてのケット・すべての周波数の解を、
1回の反復で :math:`M` 本のベクトルを加えて作る1つのブロックKrylov部分空間から求めます。

入力はこのキーワード以外変わりません。出力も同じファイル
``**_DynamicalGreen_``\ :math:`n`\ ``_``\ :math:`a`\ ``.dat``
(ブラのセットがある場合は ``**_DynamicalGreen_``\ :math:`n`\ ``_``\ :math:`a`\ ``_``\ :math:`b`\ ``.dat``)
に同じ内容で出力されます(下記の収束判定を参照)。
ブロック解法の経過は :ref:`##_SpectrumBlock.dat <Subsec:spectrumblock>` に記録されます。

**収束判定。** 1つずつ解く場合は、残差ベクトルの2ノルムがすべての周波数で
:math:`10^{-{\rm LanczosEps}}` を下回ったときに反復を終了します。
ブロック解法は、残差ブロックのフロベニウスノルム(\ :math:`M` 個のケットの残差の2ノルムの2乗和の平方根)が
すべての周波数で :math:`10^{-{\rm LanczosEps}}` 以下になったときに終了します。このとき各ケットの残差は
1つずつ解く場合の判定条件を満たしています。どちらも漸化式から得られる残差です。
``Lanczos_max`` はブロック解法の反復回数の上限です。1回の反復でハミルトニアンとの積を
:math:`2M` 回行います(シフト型BiCG法の1回の反復が2回であるのと同じく、ケット1つにつき2回)。

**ブロックに入れられないケット。** ブロックの右辺は線形独立でなければなりません。
解く前に、ケットを順に調べます。

-  ノルムが :math:`10^{-15}` 未満のケットのスペクトルはゼロとします(1つずつ解く場合と同じ)。
-  それより前のケットが張る空間までの距離が、自身のノルムの :math:`10^{-6}` 倍以下のケット
   (例えば同じ演算子を2回指定した場合や、\ :math:`S^z_{\rm total}=0` の状態に対して他のすべてのサイトの
   :math:`S^z` の後に指定した最後のサイトの :math:`S^z`)はブロックから外し、シフト型BiCG法で単独に解きます。
-  残りのケットがブロックを作ります。残りが2つ未満の場合はブロックを作りません。

**フォールバック。** ブロック解法が収束せずに終わった場合(上限 ``Lanczos_max`` に到達、
反復の途中でブロックが線形従属になった、ブレークダウン、有限でない数の発生)、その結果は捨てて、
ブロックのケットをすべてシフト型BiCG法で単独に解きます。したがって結果は(これらも収束しない場合の
エラーメッセージも)1つずつ解いた場合のものになります。フォールバックが起きたことは標準出力と
``##_SpectrumBlock.dat`` に記録されます。

**計算コスト。** ハミルトニアンとの積の回数は、1つずつ解く場合より少なくなるとは限りません。
以下は基底状態について ``LanczosEps`` = 10、周波数21点で測定した値です。「比」はブロック解法の積の回数を
:math:`M` 回の1つずつの解法の積の回数の合計で割ったものです。

.. csv-table:: ハミルトニアンとの積の回数: ブロック / 1つずつ = 比
   :header: "模型、演算子", ":math:`\eta`", ":math:`M=2`", ":math:`M=3`", ":math:`M=4`", ":math:`M=8`"
   :widths: 34, 6, 15, 15, 15, 15

   "Heisenberg鎖 16サイト、\ :math:`S^z_{\rm total}=0` (次元 12870)、\ :math:`S^z_i`", "0.3", "1084 / 1092 = 0.99", "1608 / 1636 = 0.98", "2128 / 2176 = 0.98", "3760 / 4348 = 0.86"
   "", "0.1", "3224 / 3192 = 1.01", "4896 / 4764 = 1.03", "6088 / 6340 = 0.96", "10576 / 12748 = 0.83"
   "Hubbard鎖 8サイト、\ :math:`U/t=4`\ 、ハーフフィリング (次元 4900)、\ :math:`n_{i\uparrow}`", "0.3", "2572 / 2574 = 1.00", "3798 / 3858 = 0.98", "4704 / 5128 = 0.92", "7520 / 10242 = 0.73"
   "", "0.1", "6720 / 6538 = 1.03", "9600 / 9834 = 0.98", "9016 / 13160 = 0.69", "14224 / 26166 = 0.54"
   "複素ハミルトニアンのスピン鎖 10サイト、SpinGC (次元 1024)、\ :math:`S^+_i`", "0.3", "1016 / 1024 = 0.99", "1398 / 1534 = 0.91", "1816 / 2044 = 0.89", "2768 / 4094 = 0.68"
   "", "0.1", "2928 / 2914 = 1.00", "3834 / 4374 = 0.88", "4192 / 5848 = 0.72", "3744 / 11686 = 0.32"

(:math:`\eta` は ``OmegaIm``\ 。\ :math:`\omega` の範囲は3つの模型でそれぞれ :math:`-1` から 7、\ :math:`-2` から 14、\ :math:`-1` から 9 です。)
:math:`\eta = 0.02` では、最初の2つの模型でこの閾値に到達しない場合がありました。
1つずつの解法は有限でない数が現れて停止し、ブロック解法は :math:`M` によって収束する場合と
``Lanczos_max`` = 5000 に到達する場合がありました
(後者ではブロック解法の積を費やした後に、ケットを1つずつ解きます)。

これらの模型では、ケットが少ないときの削減はわずかで、ケットが多いほど削減が大きくなります。
ブロックKrylov部分空間がヒルベルト空間全体に近づく場合(小さな系、多数のケット)に最も削減されます。
コストはこれだけではありません。ブロック解法の各反復では、\ :math:`2M` 回の積のほかに、
ライブラリ内部でヒルベルト空間のベクトルの内積を :math:`8M^2 + 4M` 回
(行列 :math:`W^{\dagger}V` と :math:`W^{\dagger}{\cal H}V`\ 、直前の2つのブロックに対する2回目の直交化、
新しい2つのブロックの正規直交化)、射影のための内積を :math:`M N_l` 回
(:math:`N_l` は ``SpectrumNumBra`` :math:`>1` のときブラのセット数、それ以外は :math:`M`)、
ベクトルの更新を約 :math:`10M^2` 回行います。同じ積の回数に対して、\ :math:`M` 回の1つずつの解法で必要な
これらの演算の回数は :math:`M` に比例します。この演算量は :math:`M^2` で増えるので、
積の回数が同じか少なくても計算時間は長くなることがあります。
大規模な計算の前に、対象の模型での効果を ``##_SpectrumBlock.dat`` で確認してください。

**メモリ。** ブロック解法は、1つずつ解く場合のベクトル(\ :math:`M` に依存しません)に加えて、
演算子セット1つにつきヒルベルト空間の次元のベクトルを7本(ケット、反復の4つのブロック、ライブラリ内部の2つのブロック)、
ブラのセット1つにつき1本(``SpectrumNumBra`` :math:`>1` の場合)保持します。
さらに、次元に依存しない複素数を :math:`N_{\omega}(3M^2 + 2N_lM + N_{\rm out}M)` 個保持します
(:math:`N_{\omega}` = ``NOmega``\ 、\ :math:`N_{\rm bra}` = ``SpectrumNumBra``\ 、\ :math:`N_{\rm out} = \max(N_{\rm bra}, 1)`)。
ライブラリ内部の各周波数の分解済みブロック、射影した解、スペクトルです。
``CHECK_Memory.dat`` の見積りには両方が含まれます。

**制限。** ``SpectrumBlock`` = 1 には ``CalcType`` CG、\ ``CalcSpec`` = Normal、
``SpectrumLoopExct`` :math:`>0`\ 、\ ``SpectrumNumOp`` :math:`>1` が必要です。
``SpectrumProjectWindow`` :math:`>0`\ 、櫻井・杉浦法、カーネル多項式法とは併用できません。
ブロック解法のリスタートはできません。\ ``residual.dat``\ 、\ ``bicg_status.dat``\ 、\ ``##_TMComponents.dat`` は
1つずつの解法だけが出力します。
MPIプロセスあたりのヒルベルト空間の次元は :math:`2^{31} - 2` 以下でなければなりません。

.. _Subsec:modpara_ss:

櫻井・杉浦法(円の内側の固有値)で使用するパラメータ
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``SSNumQuad`` :math:`>0` の場合、動的グリーン関数を
``OmegaMin``\ 、\ ``OmegaMax``\ 、\ ``NOmega`` で決まる格子点の代わりに、
複素周波数平面上の円周上の点

.. math::

   z_j = {\rm Re}\,{\tt OmegaOrg} + {\tt SSCenter} + {\tt SSRadius}\, e^{i \theta_j},
   \qquad \theta_j = \frac{2\pi (j - 1/2)}{\tt SSNumQuad}
   \quad (j = 1, \cdots, {\tt SSNumQuad})

で計算し(上の3つと ``OmegaIm``\ 、\ ``OmegaOrg`` の虚部は使用しません)、その値から櫻井・杉浦法によって
円の内側にある極と留数を求めます。

.. math::

   G(z) = \langle \Phi | \hat{B}^\dagger (z - \hat{\cal H})^{-1} \hat{A} | \Phi \rangle
   = \sum_n \frac{\langle \Phi | \hat{B}^\dagger | n \rangle \langle n | \hat{A} | \Phi \rangle}{z - E_n} .

極は(励起演算子で移った先のセクターでの)ハミルトニアンの固有値 :math:`E_n` のうち
励起状態が重みを持つもの、留数はその重みです。
すなわち、スペクトルを構成するデルタ関数の位置と重みが、幅をつけずに得られます。
結果は :ref:`##_SSEigen.dat <Subsec:sseigen>` に出力されます。
``##_DynamicalGreen.dat`` には通常どおり点 :math:`z_j` でのグリーン関数が出力されます。
固有ベクトルは計算されません。

このモードは ``CalcType`` がCG(シフトBiCG法。すべての点が1つのKrylov部分空間から得られます)
およびFullDiagの場合に、単一のスペクトルに対して使用できます
(``SpectrumLoopExct``\ 、\ ``SpectrumNumOp`` :math:`>1`\ 、\ ``SpectrumNumBra`` :math:`>1` とは併用できません)。
結果の精度はグリーン関数の精度を超えないので、BiCG法の収束判定(``LanczosEps``)は
厳しく(例えば14)してください。

.. warning::

   円の内側にある、重みを持つ固有値の数は少なく(6個程度まで)してください。
   それより多いと、周波数のべき乗を用いる方法であるため、
   エラーメッセージなしに精度が急速に失われます。
   例えば8サイトのハイゼンベルグ鎖で :math:`\hat{A} = \hat{S}^z_0` とした場合、
   固有値の誤差は、内側の固有値が4個のとき :math:`5 \times 10^{-11}`\ 、
   6個のとき :math:`3 \times 10^{-10}`\ 、8個のとき :math:`5 \times 10^{-3}` でした。
   結果を確認するには、注目する固有値のまわりで円を小さくするか、ずらして計算し直し、
   結果を比べてください。
   ``CalcSpec`` を2(保存した係数からの再計算)にすれば、行列ベクトル積なしで行えます。

-  ``SSNumQuad``

   **形式 :** int型 (デフォルト値: 0)

   **説明 :** 円周上の求積点の数(:math:`\ge 2`\ 、通常32-128程度)。
   デフォルトの0ではこのモードは無効です。
   BiCG法では、これらの点は行列ベクトル積を共有します。

-  ``SSCenter``

   **形式 :** complex型 (デフォルト値: 0)

   **説明 :** 円の中心。\ ``OmegaMin``\ 、\ ``OmegaMax`` と同様に
   ``OmegaOrg`` の実部から測った周波数で指定します。
   実部、虚部の順にスペースで区切って指定します。虚部は省略できます。

-  ``SSRadius``

   **形式 :** double型 (正の値。デフォルト値なし)

   **説明 :** 円の半径。円周が固有値のすぐ近くを通らないようにしてください。

-  ``SSNumMoment``

   **形式 :** int型 (デフォルト値: ``SSNumQuad``/4)

   **説明 :** モーメントの数、すなわちこの方法が収容できる極の数の上限
   (:math:`1 \le` ``SSNumMoment`` :math:`\le` ``SSNumQuad``/2)。
   円のすぐ外側にある固有値もこの枠を使います。
   実際に使われた数値ランクが標準出力と出力ファイルに書かれます。
   これが ``SSNumMoment`` に達した場合は警告が出力され、結果は信用できません
   (``SSNumMoment`` と ``SSNumQuad`` を増やすか、円を小さくしてください)。

-  ``SSTol``

   **形式 :** double型 (デフォルト値: 1e-12)

   **説明 :** この方法で用いるHankel行列の特異値の相対的な打ち切り値
   (:math:`0 \le` ``SSTol`` :math:`< 1`)。

.. _Subsec:modpara_kpm:

カーネル多項式法(Chebyshevモーメントによるスペクトル)で使用するパラメータ
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``KPMNumMoment`` :math:`>0` の場合、\ ``OmegaMin``\ 、\ ``OmegaMax``\ 、\ ``NOmega`` で決まる
周波数格子上の動的グリーン関数を、シフトBiCG法の代わりにカーネル多項式法(KPM)で計算します。
Chebyshevモーメント

.. math::

   \mu_n = \langle \Phi | \hat{B}^\dagger\, T_n(\tilde{\cal H})\, \hat{A} | \Phi \rangle
   \quad (n = 0, \cdots, N-1), \qquad
   \tilde{\cal H} = \frac{\hat{\cal H} - b}{a}, \quad
   a = \frac{({\tt KPMEmax} - {\tt KPMEmin})(1 + {\tt KPMMargin})}{2}, \quad
   b = \frac{{\tt KPMEmax} + {\tt KPMEmin}}{2}

(:math:`T_n`: Chebyshev多項式、\ :math:`N` = ``KPMNumMoment``)を漸化式
:math:`T_{n+1}(x) = 2 x T_n(x) - T_{n-1}(x)` で計算し、グリーン関数を級数

.. math::

   G(z) = \langle \Phi | \hat{B}^\dagger (z - \hat{\cal H})^{-1} \hat{A} | \Phi \rangle
   \simeq \frac{1}{a s} \sum_{n=0}^{N-1} (2 - \delta_{n0})\, g_n\, \mu_n\, (\zeta - s)^n ,
   \qquad \zeta = \frac{z - b}{a}, \quad s = \sqrt{\zeta - 1}\sqrt{\zeta + 1}

で求めます。\ :math:`z = \omega +` ``OmegaOrg`` です(BiCG法と同じ :math:`z` で、虚部は ``OmegaIm``)。
:math:`g_n` はカーネル ``KPMKernel`` の減衰因子です。
結果は通常の形式で ``##_DynamicalGreen.dat`` に、モーメントは
:ref:`##_KPMMoments.dat <Subsec:kpmmoments>` に出力されます。

**計算量。** ブラ演算子がない場合は行列ベクトル積1回で2個のモーメントが得られ
(:math:`N` が偶数なら :math:`N/2` 回、奇数なら :math:`(N+1)/2` 回)、
ブラ演算子がある場合は1個です(:math:`N-1` 回)。積の回数は標準出力に表示されます。
積の回数はあらかじめ決まっています。収束判定もブレークダウンもなく、
すべての周波数が同じ積を共有します。
励起状態のほかに3本のベクトルを使用します(固有値の範囲を自動で推定する間も同じです)。

**分解能と** ``OmegaIm`` **の意味。** 級数はエネルギーの :math:`N-1` 次の多項式なので、
:math:`\pi a / N` 程度より細かい構造は表せません。

-  ``KPMKernel`` 1(Jackson、デフォルト): スペクトルの各デルタ関数は、区間の中央で幅
   :math:`\sigma \simeq \pi a / N` のほぼガウス型のピークになります(区間の端に向かって狭くなります)。
   この幅はローレンツ型の幅 ``OmegaIm`` **に加わります**\ 。スペクトルは正で、振動は現れません。
   :math:`N` は必要な分解能から決め、ローレンツ型の幅が必要でなければ ``OmegaIm`` は
   :math:`\pi a / N` より小さくしてください(0でも構いません)。
-  ``KPMKernel`` 0(カーネルなし): 打ち切った級数そのものです。\ ``OmegaIm`` :math:`= \eta > 0` であれば
   厳密なグリーン関数、すなわちBiCG法の結果に収束し、誤差は :math:`e^{-N \eta / a}` のように減少します
   (ピークの高さに対して :math:`10^{-10}` の誤差には :math:`N \simeq 25\, a / \eta`)。
   モーメントが少ないと振動(Gibbs現象)が現れます。\ ``OmegaIm`` が0の場合、区間の内側では収束しません
   (警告が出力されます)。
-  ``KPMKernel`` 2(Lorentz): 幅 :math:`\lambda a / N` (:math:`\lambda` = ``KPMLambda``)のほぼローレンツ型の
   幅がつきます。この幅も ``OmegaIm`` に加わります。

**固有値の範囲。** 励起状態のセクターにおけるハミルトニアンの固有値はすべて区間
[``KPMEmin``, ``KPMEmax``] の中になければなりません(これらはエネルギーであり、\ ``OmegaOrg`` から測った周波数ではありません)。
励起状態が重みを持たない固有値についても同じです。丸め誤差によってその成分が混ざり、
Chebyshev多項式は区間の外で指数関数的に増大するためです。
この2つのキーワードがない場合、HPhiは乱数ベクトルから始めたLanczos法で最小・最大の固有値を推定し
(積は最大300回。両方の値の変化が10ステップの間にその差の :math:`10^{-3}` 未満になった時点で打ち切ります)、
区間を両側にその幅の5 %ずつ広げます。使用した区間は標準出力と ``##_KPMMoments.dat`` に出力されます。
この推定は証明ではありません。

-  漸化式のベクトルが増大した場合(区間の外に固有値があるとこうなります)、HPhiはエラーメッセージを出して停止し、
   スペクトルもモーメントも出力しません。その場合は、より広い区間を手で指定してください。
-  この判定が検出するのは発散です。区間のわずかに外にある固有値は、判定が働く前に高次のモーメントを
   損なうことがあります。疑わしい場合は、より広い区間で計算し直してください
   (スペクトルは、分解能の変化を超えて変わってはいけません)。

区間を広げて失われるのは分解能(:math:`\propto a / N`)だけです。
乱数ベクトルはプロセス数に依存するので、自動で決まる区間、および分解能の範囲内でスペクトルも
プロセス数に依存します。丸め誤差の範囲で再現する結果が必要な場合は ``KPMEmin`` と ``KPMEmax`` を指定してください。

**対応している計算。** ``CalcType`` はCGのみ。\ ``SingleExcitation`` または ``PairExcitation`` による単一のスペクトル
(ブラ演算子 ``SingleExcitationBra`` / ``PairExcitationBra`` も指定できます)。
``CalcSpec`` は1(モーメントを計算して保存)と2(保存したモーメントから、行列ベクトル積なしでスペクトルを再計算。
周波数格子、\ ``OmegaIm``\ 、カーネルを変えること、\ ``KPMNumMoment`` を減らすことができます。
区間、\ ``KPMMargin``\ 、ブラ・ケットの演算子は保存した計算のものです。ModParaの ``KPMEmin``\ 、\ ``KPMEmax``\ 、
``KPMMargin`` は使用されず、異なる場合はその旨が出力されます。ただし、指定されている場合は正しい値でなければなりません)。
ファイルは全体が検査されます(:ref:`##_KPMMoments.dat <Subsec:kpmmoments>` 参照)。
励起状態がゼロになる場合、スペクトルは0になり、すべて0のモーメントが保存されます。
次のものには対応しておらず、エラーメッセージを出して停止します:
``SpectrumLoopExct``\ 、\ ``SpectrumNumOp`` :math:`>1`\ 、\ ``SpectrumNumBra`` :math:`>1`\ 、櫻井・杉浦法のモード、
``CalcSpec`` 3-5(モーメントの計算を途中から続けることはできません)、
および ``CalcSpec`` 2でnamelistにブラ演算子がある場合。
ブラ演算子を指定して保存した計算(非対角グリーン関数)を再計算するには、\ ``CalcSpec`` 2の計算のnamelistから
``SingleExcitationBra`` / ``PairExcitationBra`` を削除してください。保存したモーメントはすでにブラとケットのものです。

-  ``KPMNumMoment``

   **形式 :** int型 (デフォルト値: 0)

   **説明 :** Chebyshevモーメントの数 :math:`N` (:math:`\ge 2`)。
   デフォルトの0ではこのモードは無効です。

-  ``KPMKernel``

   **形式 :** int型 (デフォルト値: 1)

   **説明 :** カーネル。0: なし、1: Jackson、2: Lorentz。

-  ``KPMLambda``

   **形式 :** double型 (デフォルト値: 4.0)

   **説明 :** Lorentzカーネル :math:`g_n = \sinh[\lambda (1 - n/N)] / \sinh \lambda`
   のパラメータ :math:`\lambda > 0`\ 。\ ``KPMKernel`` が2の場合のみ使用されます。

-  ``KPMEmin``\ 、\ ``KPMEmax``

   **形式 :** double型 (デフォルト値なし: Lanczos法で推定)

   **説明 :** 励起状態のセクターにおけるハミルトニアンの固有値の下限と上限。
   2つ同時に指定してください。上記の半幅 :math:`a` とその逆数は有限でなければなりません。
   ``CalcSpec`` が2の場合は使用されません(保存したモーメントのものが使われます)。

-  ``KPMMargin``

   **形式 :** double型 (デフォルト値: 0.01)

   **説明 :** 区間を :math:`[-1, 1]` ではなく
   :math:`[-1/(1 + {\tt KPMMargin}), 1/(1 + {\tt KPMMargin})]` に写します(:math:`\ge 0`)。
   範囲の端にある固有値を、展開が特異になる端点から離すためのものです。
   ``CalcSpec`` が2の場合は使用されません(保存したモーメントのものが使われます)。

実時間発展法で使用するパラメータ
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

-  ``Lanczos_max``

   **形式 :** int型 (自然数)

   **説明 :** 実時間発展法の総ステップ数を与えます。
   v3リスタートでも絶対的な総step数を表します。保存された次step以下は、
   時刻表境界の検証後に有効なno-opです。

-  ``ExpandCoef``

   実時間発展では指定が必須です。 ``INT_MAX`` 未満の正の整数を指定してください。

   旧版のraw expert-mode TEでは、省略すると警告なく1次Taylor伝播を行っていました。
   現在は入力エラーになります。同じ次数を保つ場合は ``ExpandCoef=1`` を明示し、
   高次を選ぶ場合は収束を確認してください。Standard modeではStdFaceが必ず
   この値を出力するため、この変更の影響はありません。

   **形式 :** int型 (自然数)

   **説明 :** 微小時間\ :math:`\Delta t`\ に対して実時間発展を行う際の

   .. math:: \exp\left(-i \cal H \Delta t \right) \approx \sum_{n=0}^{N}\frac{1}{n!}\left(-i \cal H \Delta t \right)^n

  に対する展開次数\ :math:`N`\ を与えます。

-  ``ExpecInterval``

   **形式 :** int型 (自然数)

   **説明 :** 相関関数の計算を行う際のステップ間隔を指定する整数。
   頻度を上げると計算コストが増大するので注意してください。

-  ``OutputInterval``

   ``OutputEigenVec=1`` の場合、および ``ReStart=1`` または2でv3 TimeEvolution
   continuation checkpointを書く場合は正の値が必要です。時刻表は保存された次stepを
   含む必要があります。明示指定したintervalと反復回数は
   ``INT_MAX`` 未満の有限な整数に限ります。

   **形式 :** int型 (自然数)

   **説明 :** 時間発展中の波動関数を出力するステップ間隔を指定する整数。
   (``CalcMod``\ ファイルで\ ``OutputEigenVec=1``\ にすると有効になります)

.. _Subsec:modpara_tekrylov:

-  ``TEKrylovDim``

   **形式 :** int型 (0 または 2 以上の整数、デフォルト値: 0)

   **説明 :** ``TEKrylovDim`` :math:`>0` のとき、各時間ステップの時間発展演算子
   :math:`\exp(-i {\cal H} \Delta t)` を、Taylor展開の代わりにKrylov部分空間法
   (:ref:`Sec:realtime_krylov`)で作用させます。 ``TEKrylovDim`` はKrylov部分空間の
   最大次元 :math:`m` です(通常は 20 - 40 程度)。
   この方法は、Taylor展開で使うベクトルに加えて、Hilbert空間の次元をもつベクトルを
   :math:`m` 本保持します(次元 :math:`\times 16 m` バイト。 ``CHECK_Memory.dat`` の見積もりに含まれ、計算の開始時にも大きさを表示します)。
   部分空間が大きいほど時間ステップのより長い部分を一度に進めることができ、
   小さいほど時間ステップをより多くの小ステップに分割します。
   どちらの場合も精度は ``TEKrylovTol`` で決まります。
   ``TEKrylovDim`` :math:`>0` のとき ``ExpandCoef`` は使用されません(有効な値である必要はあります)。
   また、ファイル ``TEKrylov.dat`` (:ref:`Subsec:tekrylov`)が出力されます。
   各ステップのHamiltonian、時刻、出力、リスタートはTaylor展開の場合と同じで、
   一方の方法で始めた計算を他方の方法で継続することもできます。
   プロセスあたりのHilbert空間の次元は :math:`2^{31} - 2` 以下である必要があります。
   このキーワードは実時間発展でのみ使用できます。

-  ``TEKrylovTol``

   **形式 :** double型 (正の数、デフォルト値: 1e-12)

   **説明 :** 時間ステップ **1回** の後の状態の誤差の推定値に対する許容値です。
   状態のノルムに対する相対値で、厳密な :math:`\exp(-i {\cal H} \Delta t)|\Phi\rangle`
   との差の2-ノルムに対するものです。各ステップの誤差は加算されるので、
   :math:`N` ステップ後の誤差は最大で1ステップの誤差の :math:`N` 倍程度になります
   (:ref:`Sec:realtime_krylov`)。丸め誤差は推定値に含まれません。
   デフォルト値では、 ``1e-9`` の場合と比べてHamiltonianとの積が1ステップあたり数回増えます
   (:ref:`Sec:realtime_krylov` の表の2つの場合では 2 回と 4 回)。
   ``TEKrylovDim`` :math:`>0` のときのみ指定できます。

-  ``TEKrylovMaxIter``

   **形式 :** int型 (自然数、デフォルト値: 100 :math:`\times` ``TEKrylovDim``)

   **説明 :** 時間ステップ1回で行うHamiltonianとの積の回数の上限です。
   この回数で時間ステップが完了しない場合、および ``TEKrylovDim`` 次元では
   時間ステップのどの部分も ``TEKrylovTol`` 以内で進められない場合は、
   メッセージを出力して(全プロセスで)計算を停止します。時間ステップを小さくするか、
   ``TEKrylovDim`` 、 ``TEKrylovMaxIter`` または ``TEKrylovTol`` を大きくしてください。
   ``TEKrylovDim`` :math:`>0` のときのみ指定できます。



TransSymを使うHubbardGC・SpinlessFermionGC
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``2Sz``、``Nup``、``Ndown``、``Ncond`` を省略してください。0を含む明示指定は
拒否します。``ParticleParity`` で偶数または奇数の粒子数に限定できます。次元、
pair項、ファイルの識別は :ref:`Subsec:TransSym` を参照してください。

TransSymを使うSpinGC
~~~~~~~~~~~~~~~~~~~~

スピン1/2のSpinGC sector（``CalcModel=4``）では ``2Sz``、``Nup``、
``Ndown``、``Ncond`` を省略してください。0を含む明示指定は無視せず拒否します。
サイト数は ``0 < Nsite < CHAR_BIT * sizeof(unsigned long)`` に制限されます。
``Lanczos_max``、``initial_iv``、CG収束パラメータは通常の意味を持ちます。
TPQ/cTPQパラメータは単一sectorの標本に対する指定です。sector cTPQの
``InvTemp`` は固有ベクトル出力を要求できません。TEは正の ``ExpandCoef``、
有限で非減少の時間列、観測量・checkpointの ``ExpecInterval`` / ``OutputInterval``
を使います。磁化モーメント、読込の意味、入力例は :ref:`Subsec:TransSym` を参照してください。
``SpinFlipParity`` でセクターに全スピン反転を加えられます。 ``2Sz=0`` の ``Spin`` でも
使えます（:ref:`Subsec:TransSymSpinFlip`）。

.. raw:: latex

   \newpage
