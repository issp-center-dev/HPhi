.. highlight:: none

.. _Subsec:kpmmoments:

KPMMoments.dat
~~~~~~~~~~~~~~

動的グリーン関数をカーネル多項式法
(:ref:`ModPara <Subsec:modpara_kpm>` ファイルで ``KPMNumMoment`` :math:`>0`)で、
``CalcSpec`` を1として計算した場合に出力されるファイルです。
Chebyshevモーメントと、その計算に使用したエネルギーの区間を出力します。
``CalcSpec`` を2としたスペクトルの再計算
(周波数格子、\ ``OmegaIm``\ 、カーネルの変更、モーメント数の削減。行列ベクトル積は行いません)の入力になります。
以下にファイル例を記載します。

::

    # Kernel polynomial method: Chebyshev moments mu_n = <B phi| T_n((H - b) / a) |A phi>
    # a = (KPMEmax - KPMEmin) (1 + KPMMargin) / 2, b = (KPMEmax + KPMEmin) / 2
    KPMNumMoment 400
    KPMEmin -5.76869877035160979e+00
    KPMEmax 3.38130122964839057e+00
    KPMMargin 1.00000000000000002e-02
    OffDiagonal 0
    # n Re[mu_n] Im[mu_n]
    0 2.99999999999999822e+00 0.00000000000000000e+00
    1 -2.26400730869358435e+00 0.00000000000000000e+00
    2 6.26838338882174298e-01 0.00000000000000000e+00
    ...

ファイル名
^^^^^^^^^^

-  ##_KPMMoments.dat

##はModParaファイル内の[string02]を表します。

ファイル形式
^^^^^^^^^^^^

-  1-2行目: ヘッダ

-  3行目: ``KPMNumMoment`` :math:`[`\ int01\ :math:`]`

-  4行目: ``KPMEmin`` :math:`[`\ double01\ :math:`]`

-  5行目: ``KPMEmax`` :math:`[`\ double02\ :math:`]`

-  6行目: ``KPMMargin`` :math:`[`\ double03\ :math:`]`

-  7行目: ``OffDiagonal`` :math:`[`\ int02\ :math:`]`

-  8行目: ヘッダ

-  9行目以降: :math:`[`\ int03\ :math:`]` :math:`[`\ double04\ :math:`]` :math:`[`\ double05\ :math:`]`

再計算で要求される形式
^^^^^^^^^^^^^^^^^^^^^^

``CalcSpec`` が2の場合、ファイルに含まれる数より少ないモーメントを要求したときも、ファイル全体が検査されます。
以下を満たさない場合はエラーメッセージを出して停止します。

-  ``KPMNumMoment``\ 、\ ``KPMEmin``\ 、\ ``KPMEmax``\ 、\ ``KPMMargin``\ 、\ ``OffDiagonal`` の5行がこの順に、
   それぞれ値を1つ伴って現れる: :math:`N \ge 2` (整数。ModParaの ``KPMNumMoment`` 以上)、
   ``KPMEmin`` :math:`<` ``KPMEmax``\ 、\ ``KPMMargin`` :math:`\ge 0`
   (半幅 :math:`a` とその逆数が有限であること)、\ ``OffDiagonal`` は0か1。
-  続いて、番号 :math:`0, 1, \cdots, N-1` をこの順に持つちょうど :math:`N` 行があり、
   各行は番号と有限な2つの数値のみからなる(余分な列は不可)。
-  それ以外のものを含まない。\ ``#`` で始まる行と空行はどこにあっても構いません(最後のモーメントの後も可)。
   改行はLF、CRLFのどちらでも読め、最後の行は改行で終わっていなくても構いません。
   空のファイル、NULバイトを含むファイル、1 GiBを超えるファイルはエラーになります。
   通常のファイルでないもの(ディレクトリ、FIFO、デバイス)も同様です。

励起状態がゼロになる場合(演算子が入力ベクトルを消す場合)は、すべてのモーメントが0のファイルが出力されます
(ブラ演算子を指定した場合 ``OffDiagonal`` は1のままです。コメント行が1行追加され、\ ``KPMEmin``\ 、\ ``KPMEmax`` の指定がなければ区間は :math:`[-1, 1]` になります)。
このファイルから再計算すると、スペクトルは0になります。

パラメータ
^^^^^^^^^^

-  :math:`[`\ int01\ :math:`]`

   **形式 :** int型

   **説明 :** モーメントの数 :math:`N` (9行目以降の行数)。

-  :math:`[`\ double01\ :math:`]`\ 、\ :math:`[`\ double02\ :math:`]`\ 、\ :math:`[`\ double03\ :math:`]`

   **形式 :** double型

   **説明 :** スケールしたハミルトニアン :math:`\tilde{\cal H} = (\hat{\cal H} - b) / a`\ 、
   :math:`a = ([`\ double02\ :math:`] - [`\ double01\ :math:`]) (1 + [`\ double03\ :math:`]) / 2`\ 、
   :math:`b = ([`\ double02\ :math:`] + [`\ double01\ :math:`]) / 2` を定めるエネルギーの区間とマージン。
   ``KPMEmin``\ 、\ ``KPMEmax``\ 、\ ``KPMMargin`` の値、またはHPhiが推定した区間です。
   再計算で全く同じ数値が使われるよう、有効数字17桁で出力されます。

-  :math:`[`\ int02\ :math:`]`

   **形式 :** int型

   **説明 :** ブラ演算子を指定した場合(:math:`\hat{B} \ne \hat{A}`)は1、それ以外は0。
   再計算では使用されません(0か1でなければなりません)。

-  :math:`[`\ int03\ :math:`]`

   **形式 :** int型

   **説明 :** モーメントの番号 :math:`n` (:math:`0, 1, \cdots, N-1`)。

-  :math:`[`\ double04\ :math:`]`\ 、\ :math:`[`\ double05\ :math:`]`

   **形式 :** double型

   **説明 :** :math:`\mu_n = \langle \Phi | \hat{B}^\dagger\, T_n(\tilde{\cal H})\, \hat{A} | \Phi \rangle`
   の実部と虚部。\ :math:`\mu_0` は :math:`\langle \Phi | \hat{B}^\dagger \hat{A} | \Phi \rangle`\ 、
   すなわちスペクトルの積分値です
   (ブラ演算子がない場合は励起状態のノルムの2乗で、このときモーメントはすべて実数です)。
