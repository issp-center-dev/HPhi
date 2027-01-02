.. highlight:: none

計算条件のパラメータ
~~~~~~~~~~~~~~~~~~~~~~

*  ``2S``

   **形式 :** 正の整数(デフォルト値は\ ``1``)

   **説明 :**
   スピン模型での局在スピンの大きさ\ :math:`S`\ の2倍を指定します。 (例/
   :math:`1/2`\ スピンならば\ ``1``)

*  ``Solver``, ``ExpecMode``

   ``method = "FullDiag"`` のとき、``Solver`` は対角化バックエンド（0 LAPACK、
   1 ScaLAPACK、2 MAGMA、3 ELPA）、``ExpecMode`` は物理量の計算法（0 逐次、
   1 固有状態ごとの並列、2 トレース）を指定します。モード1・2はScaLAPACKかELPAを
   必要とし、1プロセス実行ではモード0になります。例えばScaLAPACKビルドでは
   ``Solver = 1`` と ``ExpecMode = 1`` を指定できます。省略時は既存のバックエンド
   選択規則を使い、物理量はモード0で計算します。詳細は :ref:`Subsec:calcmod` を参照してください。

*  ``Restart``

   **形式 :** 文字列(\ ``"None"``, ``"Restart_out"``, ``"Restart_in"``,
   ``"Restart"``\ のいずれか。デフォルトは\ ``"None"``)

   **説明 :** 再計算に関する設定を行う。
   ``"None"``\ では再計算に関連するファイル出力をしない。
   ``"Restart_out"``\ では一から計算を始めて、
   反復が終了した時点で再計算用のデータをファイル出力する。
   ``"Restart_in"``\ では再計算用のデータをファイルから受け取り途中から計算を始める。
   ``"Restart"``\ では再計算用のデータをファイルから受け取り途中から計算を始め、
   反復が終了した時点で再計算用のデータをファイル出力する。

   CG、mTPQ、cTPQ、TimeEvolutionはraw基底と ``TransSym`` 基底でv3継続
   checkpointを使います。v3ではMPI process数とsector metadata layout 0/1を変更できます。
   ``EigenVecIO="In"`` の状態importは新しい評価・時刻列を開始し、
   solver継続ではありません。Lanczos/spectrum restartは別のlegacy経路です。

*  ``CheckpointInterval``

   **形式 :** 0以上 ``INT_MAX`` 未満の整数（デフォルトは省略で、``0`` と同じ）

   **説明 :** CG、mTPQ、cTPQの周期v3 checkpoint間隔です。0は終端だけで
   出力します。正の値には ``Restart_out`` または ``Restart`` が必要です。
   TimeEvolutionは代わりに ``OutputInterval`` を使います。Standard modeは
   指定された場合だけこのexpert parameterを出力します。

*  ``RestartSourceRanks``

   **形式 :** 0以上 ``INT_MAX`` 未満の整数（デフォルトは省略で、``0`` と同じ）

   **説明 :** restart/import vector fileに期待するprocess数です。legacy raw fileでは
   0は現在の数を表し、rank数を変更する読込には保存数の明示が必要です。v3とsector
   v1/v2は自己記述し自動再配置します。v3継続ではこのparameterを無視して各manifest行を
   使います。v3およびsector v1/v2の状態importでは正の値は任意ですが、headerと一致する
   必要があります。Standard modeは指定された場合だけ出力します。

*  ``Lanczos_max``

   **形式 :** 整数(デフォルト値は\ ``2000``)

   **説明 :** ランチョスステップの上限、LOBCGステップの上限、
   TPQステップ数、時間発展ステップ数、BiCGステップの上限を指定します。v3継続では
   絶対的な総数・最終上限で、小さくして保存した次step未満にしても有効なno-op評価に
   なります。legacy CGとLanczosは従来の追加stepの意味を維持します。
   BiCGスペクトルの続きの計算(``CalcSpec`` = ``"Restart_in"`` または ``"Restart"``)でも、
   追加の反復回数の上限です。

*  ``initial_iv``

   **形式 :** 整数(デフォルト値は\ ``-1``)

   **説明 :** 初期条件のベクトルを与えます。

   -  ランチョス法

      -  カノニカル集団かつ ``initial_iv`` :math:`\geq 0`\ の場合

         ノンゼロの成分が指定されます。

      -   ``initial_iv`` :math:`< 0`\ の場合

         乱数のシードが指定され、全ての成分に対して係数がランダムに与えられます。なお、グランドカノニカルの場合は初期状態として多くの状態を持つよう、こちらの様式が適用されます。

   -  TPQ法

      乱数のシードが指定され、全ての成分に対して係数がランダムに与えられます。

   初期ベクトル設定の詳細については、:ref:`Ch:Algorithm` を参照ください。

*  ``exct``

   **形式 :** 整数(デフォルト値は\ ``1``)

   **説明 :** ``method="Lancoz"``\ ではエネルギーの低いものから数えて、
   何番目の固有状態を計算するかを指定します。
   ``method="CG"``\ の時には求める固有状態の本数を指定します。

   **Note**: ``nvec`` :math:`>=` ``exct`` を満たす必要があります。

*  ``LanczosEps``

   **形式 :** 整数(デフォルト値は\ ``14``)

   **説明 :** ランチョスの収束判定条件を指定します。
   対象の固有値の相対変化（固有値が0のときは差の絶対値）が
   :math:`10^{-{\tt LanczosEps}}` 未満になったら収束したと判断します。
   ``method="CG"`` の残差による判定条件と物理量の確認例は
   :ref:`cg-correlation-convergence` を参照してください。

*  ``LanczosTarget``

   **形式** 整数（既定値 ``2``）

   通常基底の Lanczos 法で収束判定に用いる固有値の添字を0から数えて指定します。
   ``exct`` 未満の値は ``exct`` に引き上げ、上限を基底の次元から1を引いた値とします。
   :ref:`ModPara <Subsec:modpara>` を参照してください。

*  ``LargeValue``

   **形式 :** 実数(デフォルト値は下記参照)

   **説明 :**
   mTPQ法で使う :math:`l-\mathcal{H}/N_{s}`\ の\ :math:`l`\ 。
   ハミルトニアンの各項の係数の絶対値の総和をサイト数で割ったものがデフォルト値になります。
   cTPQ計算では, ``LargeValue`` は虚時間発展の刻み幅として使われます( :math:`\Delta\tau=1/LargeValue`).
   :math:`\Delta\tau` の定義はアルゴリズムの章を見てください(:ref:`Ch:algorithm`) 。
   CG法でも、エキスパートモードの入力で対角前処理を有効にすると ``LargeValue`` を使用します。
   入力の生成後にN体項を追加する場合は :ref:`NBodyInterAllのCG設定 <nbodyinterall_cg>` を参照してください。

*  ``NumAve``

   **形式 :** 整数(デフォルト値は\ ``5``)

   **説明 :** (TPQ法のみで使用)独立なrunを何回行うかを指定します。

*  ``ExpecInterval``

   **形式 :** 整数(デフォルト値は\ ``20``)

   **説明 :**
   (TPQ法のみで使用)相関関数の計算を何回のTPQステップおきに行うかの指定。
   頻度を上げると計算コストが増大するので注意してください。

*  ``OutputMode``

  **形式 :** ``"none"``, ``"correlation"``,
   ``"full"``\ のいずれか(デフォルトは\ ``correlation``)

   **説明 :** 計算を行う相関関数を指定します。
   ``"none"``\ の場合は相関関数を計算しません。
   ``"correlation"``\ を指定した場合には、付属のユーティリティ
   ``fourier``\ でサポートするものに対応した相関関数を計算します。
   詳しくは\ ``doc/fourier/``\ 内のマニュアルを参照してください。
   ``"full"``\ を指定した場合には、
   1体部分はすべての\ :math:`i, j, \sigma, \sigma'`\ について
   :math:`\langle c_{i \sigma}^{\dagger}c_{j \sigma'} \rangle`\ を、
   2体部分はすべての\ :math:`i_1, i_2, i_3, i_4, \sigma_1, \sigma_2, \sigma_3, \sigma_4`\ について
   :math:`\langle c_{i_1 \sigma_1}^{\dagger}c_{i_2 \sigma_2} c_{i_3 \sigma_3}^{\dagger}c_{i_4 \sigma_4} \rangle`
   を計算します。
   スピン系の演算子はBogoliubov表現により生成消滅演算子で表されています。
   詳しくは :ref:`Sec:sec_bogoliubov_rep` をご覧ください。

*  ``InitialVecType``

   **形式 :** 文字 (``"C"``, ``"R"``\ のいずれか。
   デフォルトは\ ``"C"``)

   **説明 :** 固有ベクトルの初期値の型を指定する。
   ``C``\ では複素数型、\ ``R``\ では実数型とする。

*  ``EigenVecIO``

   **形式 :** 文字列(\ ``"None"``, ``"Out"``, ``"In"``\ のいずれか。
   デフォルトは\ ``"None"``)

   **説明 :** 固有ベクトルの入出力を指定する。
   ``"None"``\ では固有ベクトルの入出力を行わない。
   ``"Out"``\ では求めた固有ベクトルをファイルに出力する。
   ``"In"``\ では固有ベクトルをファイルから取り出し、
   その後の計算(動的グリーン関数など)を行う。

-  ``OutputIO``

   **形式 :** 文字列 (\ ``"None"``, ``"Out"``, ``"In"``\ のいずれか。
   デフォルトは\ ``"None"``)

   **説明 :** (FullDiagのみ有効) ハミルトニアンの入出力を指定します。
   ``"None"``\ では 入出力なし。
   ``"Out"``\ では出力あり。
   ``"In"``\ では入力あり。

-  ``OutputExcitedVec``

   **形式 :** 文字列 (\ ``"None"``, ``"Out"``\ のいずれか。
   デフォルトは\ ``"None"``)

   **説明 :** (動的グリーン関数を計算するモードの場合のみ有効) 励起ベクトルの出力の指定を行います。
   ``"None"``\ では 出力なし。
   ``"Out"``\ では出力あり。

.. raw:: latex

   \newpage

.. _cg-correlation-convergence:

近接準位における CG の収束と相関の確認
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``exct`` で指定した各状態について、現在の規格化ベクトルを :math:`v_j`、
対応する近似固有値を :math:`\theta_j` とすると、CG の収束条件は次式です。

.. math::

   \max_j \|H v_j-\theta_j v_j\|_2
   < 10^{-\mathrm{LanczosEps}/2}\max(1,\max_j |\theta_j|).

CG のステップファイルには各反復の最大残差としきい値が記録されます。
求める最後の準位とその次の準位が近い場合、エネルギーがよく一致していても、
固有ベクトルには隣の状態の成分が残り得ます。``exct`` を1つ増やし、
``LanczosEps`` を大きくして、**同じ状態のエネルギーと目的の物理量** を
比較してください。反復上限に達した場合は ``Lanczos_max`` も増やします。
厳密に縮退した準位では、縮退部分空間内のベクトルの取り方に自由度があります。
縮退準位全体での物理量の和を比較するか、別の保存量で状態を識別してください。

:download:`環の入力生成スクリプト <../../../../../samples/cg_convergence/make_ring.py>`
は16サイトの自由スピンレス環に8粒子を置き、運動量 :math:`2\pi\times4/16`
のセクターを指定します。``HPhi`` を PATH 上に置き、次の3条件をそれぞれ
新しいディレクトリで実行します。

.. code-block:: sh

   python3 make_ring.py three --states 3 --precision 16
   python3 make_ring.py four --states 4 --precision 16
   python3 make_ring.py tight --states 4 --precision 18
   export OMP_NUM_THREADS=2 HPHI_SYMMETRY_BASIS_LAYOUT=replicated
   for dir in three four tight; do
     (cd "$dir" && mpiexec -n 3 HPhi -e names.def) || break
     awk '$1=="State" {s=$2} $1=="Energy" && s==2 {print $2}' "$dir/output/zvo_energy.dat"
     awk '{print $9, $10}' "$dir/output/zvo_cisajscktalt_eigen2.dat"
   done

この例は第3状態のエネルギーと、密度相関 :math:`\langle n_9 n_{13}\rangle`
の実部・虚部を表示します。第3準位の厳密なエネルギーは
:math:`-7.70699673066295` で、第4準位との間隔は :math:`2.8711\times10^{-4}`
です。第3状態が占有する運動量は :math:`2\pi m/16`
（:math:`m=0,1,8,9,11,12,13,14`）で、サイト9と13は環上で隣り合います。
したがって Wick の定理による密度相関の厳密値は
:math:`(8/16)^2-|\sum_m e^{2\pi i m/16}/16|^2=0.198683315685375` です。
3条件をこの厳密値と照合すると、状態数と要求精度が相関に与える影響を確認できます。

3ランクでの実行例では、3条件とも第3状態のエネルギーは
:math:`5\times10^{-14}` 以内で一致しました。密度相関の絶対誤差は順に
:math:`1.17\times10^{-7}`、:math:`1.61\times10^{-9}`、
:math:`3.15\times10^{-10}` でした。末尾の桁はビルド環境によって変わります。
