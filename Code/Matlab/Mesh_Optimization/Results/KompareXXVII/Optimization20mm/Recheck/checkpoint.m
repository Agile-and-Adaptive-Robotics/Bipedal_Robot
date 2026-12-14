function checkpoint(msg)
fp=fopen('CHECKPOINT.md','a');fprintf(fp,'- %s %s\n',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')),msg);fclose(fp);disp(msg);
end
