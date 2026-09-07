function send_serial_data(p1, p2, p3, p4, p5, p6)
%SEND_SERIAL_DATA  向 Arduino 发送 6 个电机的绝对目标步数

    % 使用 persistent 保存串口句柄，只初始化一次
    persistent puerto_serial

    % === 1) 如果还没有打开串口，就初始化 ===
    if isempty(puerto_serial) || ~isvalid(puerto_serial)
        ports = serialportlist("available");
        if isempty(ports)
            error('没有找到任何可用串口，请检查 Arduino 是否连接！');
        end

        disp('检测到以下可用串口：');
        disp(ports);

        % ★ 建议直接指定你知道的端口，比如 "COM6"
        %    如果你想自动选第一个端口，也可以用 ports(1)
        serialName = "COM6";
        if ~any(ports == serialName)
            % 找不到 COM6，就退而选第一个，避免报错卡死
            warning('未找到端口 %s，改用 %s', serialName, ports(1));
            serialName = ports(1);
        end

        puerto_serial = serialport(serialName, 115200);
        configureTerminator(puerto_serial, "LF");  % 以换行作为终止
        flush(puerto_serial);                      % 清空缓冲区
        pause(1.0);                                % 给 Arduino 一点 reset 时间

        disp(['成功连接到端口>>> ', puerto_serial.Port]);

        % 如果 Arduino 上电会打印一行 "[Stepper] Ready..."，可以读掉
        if puerto_serial.NumBytesAvailable > 0
            junk = readline(puerto_serial); %#ok<NASGU>
        end
    end

    % === 2) 发送数据 ===
    data_string = sprintf('%d,%d,%d,%d,%d,%d', p1, p2, p3, p4, p5, p6);
    % 不要每次 flush，会把还没读的回传也清掉
    writeline(puerto_serial, data_string);   % 自动加 '\n'

    fprintf('Sent: %s\n', data_string);

    % 如果你想看 Arduino 回显，可以非阻塞地读一下（可选）
    pause(0.001);  % 给对面一点点时间
    if puerto_serial.NumBytesAvailable > 0
        valor_f = readline(puerto_serial);
        disp(valor_f);
    end
end


